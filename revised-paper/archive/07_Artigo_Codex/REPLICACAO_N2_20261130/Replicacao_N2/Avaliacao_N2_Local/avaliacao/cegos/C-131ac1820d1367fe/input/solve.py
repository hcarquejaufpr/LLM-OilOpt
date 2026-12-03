#!/usr/bin/env python3
"""Exact disjunctive MILP for the public P2 surrogate problem."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "shared/problema_p2_public.json").read_text())
WELLS = DATA["wells"]


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer = [], [], [], []
        self.rows, self.lo, self.hi = [], [], []

    def var(self, name, lb=-np.inf, ub=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lb)
        self.ub.append(1 if binary else ub)
        self.integer.append(int(binary))
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.lo.append(lo)
        self.hi.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for j, row in enumerate(self.rows):
            for k, v in row.items():
                rr.append(j)
                cc.append(k)
                vv.append(v)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for k, v in objective.items():
            c[k] = v
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(a, self.lo, self.hi),
                    options={"mip_rel_gap": 1e-9})


def pwl(m, name, argument, table):
    """An exact union of closed line segments, including shared endpoints."""
    x, f = table["nodes"], table["values"]
    if len(x) != len(f) or len(x) < 2 or any(b <= a for a, b in zip(x, x[1:])):
        raise ValueError(f"invalid PWL table: {name}")
    z = [m.var(f"{name}.segment.{j}", binary=True) for j in range(len(x)-1)]
    t = [m.var(f"{name}.fraction.{j}", lb=0, ub=1) for j in range(len(z))]
    value = m.var(f"{name}.value")
    m.eq({j: 1 for j in z}, 1)
    for sj, tj in zip(z, t):
        m.row({tj: 1, sj: -1}, hi=0)
    m.eq({argument: 1, **{sj: -x[j] for j, sj in enumerate(z)},
          **{tj: -(x[j+1]-x[j]) for j, tj in enumerate(t)}}, 0)
    m.eq({value: 1, **{sj: -f[j] for j, sj in enumerate(z)},
          **{tj: -(f[j+1]-f[j]) for j, tj in enumerate(t)}}, 0)
    return value


def build(epsilon):
    d = DATA
    m = Model()
    q = {}
    for w in WELLS:
        low, high = ([d["decision_variables"]["fixed"][w]] * 2
                     if w in d["decision_variables"]["fixed"]
                     else d["decision_variables"]["domains"][w])
        q[w] = m.var("q."+w, low, high)
    m.row({v: 1 for v in q.values()}, hi=d["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    own2 = pwl(m, "own2_INJECT3", own3, d["pwl_functions"]["own2_INJECT3"])
    Q2 = pwl(m, "Q2", Q, d["pwl_functions"]["Q2"])

    r = {}
    deficits = {}
    clips = {}
    for w in WELLS:
        r[w] = m.var("r."+w)
        co = d["layer1_deficit_models"][w]
        if not co:
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        own = m.var("own."+w) if w != "INJECT3" else own3
        if w != "INJECT3":
            m.eq({own: 20, q[w]: -1}, -80)
        deficit = m.var("deficit."+w)
        deficits[w] = deficit
        expression = {deficit: 1, Q: -co.get("Q", 0), own: -co.get("own", 0)}
        if "own2" in co:
            expression[own2] = -co["own2"]
        if "Q2" in co:
            expression[Q2] = -co["Q2"]
        m.eq(expression, co.get("intercept", 0))
        clip = m.var("clip."+w, lb=0)
        clips[w] = clip
        sign = m.var("positive."+w, binary=True)
        # The published bounds are used only as valid Big-M constants.
        # Outward rounding protects against decimal representation at endpoints.
        low, high = d["deficit_bounds"][w]
        low -= 1e-8
        high += 1e-8
        m.row({clip: 1, deficit: -1}, lo=0)
        m.row({clip: 1, sign: -high}, hi=0)
        m.row({clip: 1, deficit: -1, sign: -low}, hi=-low)
        m.eq({r[w]: 1, q[w]: -1, clip: 1}, 0)

    Z = m.var("Z")
    m.eq({Z: 20, **{v: -1 for v in r.values()}}, -600)
    Z2 = pwl(m, "Z2", Z, d["pwl_functions"]["Z2"])
    fw = d["layer2"]["FWIT"]["coefficients"]
    m.row({Z: 1}, hi=(epsilon-fw["intercept"])/fw["Z"])
    regimes = {}
    ext = d.get("experimental_extension")
    if ext:
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            y = m.var("regime."+w, binary=True)
            regimes[w] = y
            lo, hi = d["decision_variables"]["domains"][w]
            # y=0 permits q<=threshold; y=1 permits q>=threshold.
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({regimes[w]: 1 for w in ext["wells"]}, hi=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    fo = d["layer2"]["FOPT"]["coefficients"]
    # Scale objective only; constant does not affect the maximizer.
    objective = {r[w]: -fo["r"+str(i+1)]/20000 for i, w in enumerate(WELLS)}
    objective[Z2] = -fo["Z2"]/1000
    return m, q, r, deficits, clips, regimes, objective


def interpolate(x, table):
    nodes, values = table["nodes"], table["values"]
    for j in range(len(nodes)-1):
        if nodes[j]-1e-7 <= x <= nodes[j+1]+1e-7:
            return values[j] + (x-nodes[j])*(values[j+1]-values[j])/(nodes[j+1]-nodes[j])
    raise ValueError("solution outside PWL domain")


def evaluate(q):
    d = DATA
    Q = (sum(q.values())-600)/20
    own2 = interpolate((q["INJECT3"]-80)/20, d["pwl_functions"]["own2_INJECT3"])
    Q2 = interpolate(Q, d["pwl_functions"]["Q2"])
    r = {}
    for w in WELLS:
        c = d["layer1_deficit_models"][w]
        own = (q[w]-80)/20
        deficit = (c.get("intercept", 0) + c.get("Q", 0)*Q + c.get("own", 0)*own
                   + c.get("own2", 0)*own2 + c.get("Q2", 0)*Q2)
        r[w] = q[w] - min(max(deficit, 0), q[w])
    Z = (sum(r.values())-600)/20
    Z2 = interpolate(Z, d["pwl_functions"]["Z2"])
    fo = d["layer2"]["FOPT"]["coefficients"]
    FOPT = fo["intercept"] + sum(fo["r"+str(i+1)]*(r[w]-80)/20
                                  for i, w in enumerate(WELLS)) + fo["Z2"]*Z2
    fw = d["layer2"]["FWIT"]["coefficients"]
    FWIT = fw["intercept"]+fw["Z"]*Z
    return r, sum(r.values()), FOPT, FWIT


def run(epsilon):
    if not math.isfinite(epsilon):
        raise ValueError("epsilon must be finite")
    m, q, r, deficits, clips, regimes, obj = build(epsilon)
    sol = m.solve(obj)
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(sol.status, "error")
    out = {"status": status, "epsilon_FWIT": epsilon, "requested": None,
           "realized": None, "R": None, "FOPT": None, "FWIT": None,
           "solver_gap": None}
    if sol.x is not None:
        requested = {w: float(sol.x[k]) for w, k in q.items()}
        realized, total, fopt, fwit = evaluate(requested)
        out.update(requested=requested, realized=realized, R=total,
                   FOPT=fopt, FWIT=fwit,
                   solver_gap=float(sol.mip_gap) if hasattr(sol, "mip_gap") else None)
        if regimes:
            out["regimes"] = {w: int(round(sol.x[k])) for w, k in regimes.items()}
        out["verification"] = {
            "max_realized_residual": max(abs(realized[w]-sol.x[r[w]]) for w in WELLS),
            "FWIT_excess": max(0.0, fwit-epsilon),
            "requested_capacity_excess": max(0.0, sum(requested.values())-DATA["decision_variables"]["capacity_requested"]),
        }
    elif regimes:
        out["regimes"] = None
    out["solver_message"] = sol.message
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--epsilon", type=float, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    try:
        result = run(args.epsilon)
    except Exception as exc:
        result = {"status": "error", "epsilon_FWIT": args.epsilon if math.isfinite(args.epsilon) else str(args.epsilon),
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "regimes": None, "error": str(exc)}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    if result["status"] != "optimal":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
