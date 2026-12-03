#!/usr/bin/env python3
"""Exact mixed integer linear model for the public P2 instance."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.objective, self.objective_constant = [], {}, 0.0

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, name, terms, lo=-math.inf, hi=math.inf):
        terms = {int(k): float(v) for k, v in terms.items() if v != 0}
        self.rows.append((name, terms, float(lo), float(hi)))

    def export(self, epsilon):
        return {
            "schema": "public-p2-exact-milp-v1",
            "source": "shared/problema_p2_public.json",
            "epsilon_FWIT": epsilon,
            "sense": "minimize (negative FOPT / 1000)",
            "objective_constant": self.objective_constant,
            "variables": [{"name": n,
                           "lower": None if not math.isfinite(self.lower[i]) else self.lower[i],
                           "upper": None if not math.isfinite(self.upper[i]) else self.upper[i],
                           "integer": bool(self.integer[i])} for i, n in enumerate(self.names)],
            "objective": {self.names[k]: v for k, v in self.objective.items()},
            "constraints": [{"name": n, "terms": {self.names[k]: v for k, v in t.items()},
                             "lower": None if not math.isfinite(lo) else lo,
                             "upper": None if not math.isfinite(hi) else hi}
                            for n, t, lo, hi in self.rows],
        }

    def solve(self):
        ri, ci, values = [], [], []
        for i, (_, terms, _, _) in enumerate(self.rows):
            for j, v in terms.items():
                ri.append(i); ci.append(j); values.append(v)
        a = coo_matrix((values, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for k, v in self.objective.items():
            c[k] = v
        return milp(c, integrality=np.asarray(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(a, [x[2] for x in self.rows],
                                                 [x[3] for x in self.rows]),
                    options={"mip_rel_gap": 1e-9, "time_limit": 100.0})


def interp(x, fn):
    xs, ys = fn["nodes"], fn["values"]
    if x < xs[0] - 1e-6 or x > xs[-1] + 1e-6:
        raise ValueError("piecewise argument outside public nodes")
    for j in range(len(xs)-1):
        if x <= xs[j+1] + 1e-10:
            t = min(1.0, max(0.0, (x-xs[j])/(xs[j+1]-xs[j])))
            return ys[j] + t*(ys[j+1]-ys[j])
    return ys[-1]


def add_pwl(m, label, x, fn):
    """Disaggregated segment graph: one active interval, including endpoints."""
    xs, ys = fn["nodes"], fn["values"]
    y = m.var(label)
    b = [m.var(f"{label}.segment.{j}", binary=True) for j in range(len(xs)-1)]
    t = [m.var(f"{label}.fraction.{j}", lo=0, hi=1) for j in range(len(b))]
    m.row(f"{label}.one_segment", {v: 1 for v in b}, lo=1, hi=1)
    for j in range(len(b)):
        m.row(f"{label}.fraction_gate.{j}", {t[j]: 1, b[j]: -1}, hi=0)
    xt = {x: 1}
    yt = {y: 1}
    for j in range(len(b)):
        xt[b[j]] = -xs[j]; xt[t[j]] = -(xs[j+1]-xs[j])
        yt[b[j]] = -ys[j]; yt[t[j]] = -(ys[j+1]-ys[j])
    m.row(f"{label}.argument", xt, lo=0, hi=0)
    m.row(f"{label}.value", yt, lo=0, hi=0)
    return y


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    fixed = p["decision_variables"]["fixed"]
    domains = p["decision_variables"]["domains"]
    q = {w: m.var(f"q.{w}", *( [fixed[w], fixed[w]] if w in fixed else domains[w])) for w in wells}
    r = {w: m.var(f"r.{w}") for w in wells}
    m.row("requested_capacity", {q[w]: 1 for w in wells}, hi=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.row("Q_definition", {Q: 20, **{q[w]: -1 for w in wells}}, lo=-600, hi=-600)
    own3 = m.var("own.INJECT3")
    m.row("own3_definition", {own3: 20, q["INJECT3"]: -1}, lo=-80, hi=-80)
    own2_3 = add_pwl(m, "own2_INJECT3", own3, p["pwl_functions"]["own2_INJECT3"])
    Q2 = add_pwl(m, "Q2", Q, p["pwl_functions"]["Q2"])

    for w in wells:
        co = p["layer1_deficit_models"][w]
        if not co:
            m.row(f"realized.{w}", {r[w]: 1, q[w]: -1}, lo=0, hi=0)
            continue
        d = m.var(f"deficit.{w}")
        terms = {d: 1, q[w]: -co.get("own", 0)/20, Q: -co.get("Q", 0)}
        if w == "INJECT3":
            terms[own2_3] = -co["own2"]
            terms[Q2] = -co["Q2"]
        constant = co.get("intercept", 0) - 4*co.get("own", 0)
        m.row(f"deficit_definition.{w}", terms, lo=constant, hi=constant)
        clip = m.var(f"clip.{w}", lo=0)
        positive = m.var(f"positive.{w}", binary=True)
        dlo, dhi = p["deficit_bounds"][w]
        # Public bounds are only used to choose valid Big-M constants.
        mp = max(0, dhi) + 1e-6
        mn = max(0, -dlo) + 1e-6
        m.row(f"clip_lower.{w}", {clip: 1, d: -1}, lo=0)
        m.row(f"clip_positive.{w}", {clip: 1, positive: -mp}, hi=0)
        m.row(f"clip_negative.{w}", {clip: 1, d: -1, positive: mn}, hi=mn)
        m.row(f"realized.{w}", {r[w]: 1, q[w]: -1, clip: 1}, lo=0, hi=0)

    Z = m.var("Z")
    m.row("Z_definition", {Z: 20, **{r[w]: -1 for w in wells}}, lo=-600, hi=-600)
    Z2 = add_pwl(m, "Z2", Z, p["pwl_functions"]["Z2"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    # Scaling the objective does not change its maximizer.
    m.objective = {r[w]: -fc[f"r{i}"]/20000 for i, w in enumerate(wells, 1)}
    m.objective[Z2] = -fc["Z2"]/1000
    m.objective_constant = -(fc["intercept"]-4*sum(fc[f"r{i}"] for i in range(1,9)))/1000
    fw = p["layer2"]["FWIT"]["coefficients"]
    m.row("epsilon_FWIT", {Z: fw["Z"]/1e6},
          hi=(epsilon-fw["intercept"])/1e6)

    ext = p.get("experimental_extension")
    regimes = {}
    if ext:
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            y = regimes[w] = m.var(f"regime.{w}", binary=True)
            lo, hi = domains[w]
            # y=0 => q<=T; y=1 => q>=T; both permit q=T.
            m.row(f"regime_upper.{w}", {q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row(f"regime_lower.{w}", {q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row("regime_cardinality", {regimes[w]: 1 for w in ext["wells"]}, hi=ext["max_high_regimes"])
        m.row("regime_group_capacity", {q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    return m, q, r, regimes


def report(p, epsilon, m, q, r, regimes, result):
    if result.x is None or result.status != 0:
        status = {1: "limit_reached", 2: "infeasible", 3: "unbounded"}.get(result.status, "solver_error")
        out = {"status": status, "epsilon_FWIT": epsilon, "requested": None,
               "realized": None, "R": None, "FOPT": None, "FWIT": None,
               "solver_gap": None, "solver_message": str(result.message)}
        if regimes:
            out["regimes"] = None
        return out
    requested = {w: float(result.x[q[w]]) for w in p["wells"]}
    realized = {w: float(result.x[r[w]]) for w in p["wells"]}
    R = sum(realized.values())
    Z = (R-600)/20
    fc = p["layer2"]["FOPT"]["coefficients"]
    fopt = fc["intercept"] + sum(fc[f"r{i}"]*(realized[w]-80)/20 for i,w in enumerate(p["wells"],1))
    fopt += fc["Z2"]*interp(Z, p["pwl_functions"]["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    out = {"status": "optimal", "epsilon_FWIT": epsilon, "requested": requested,
           "realized": realized, "R": R, "FOPT": fopt,
           "FWIT": fw["intercept"]+fw["Z"]*Z,
           "solver_gap": float(result.mip_gap)}
    if regimes:
        out["regimes"] = {w: int(round(result.x[k])) for w,k in regimes.items()}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epsilon", type=float, required=True)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--export-model", type=Path, help="write the instantiated linear model")
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    m, q, r, regimes = build(p, args.epsilon)
    if args.export_model:
        args.export_model.write_text(json.dumps(m.export(args.epsilon), indent=2, allow_nan=False)+"\n")
    result = m.solve()
    args.output.write_text(json.dumps(report(p, args.epsilon, m, q, r, regimes, result), indent=2)+"\n")


if __name__ == "__main__":
    main()
