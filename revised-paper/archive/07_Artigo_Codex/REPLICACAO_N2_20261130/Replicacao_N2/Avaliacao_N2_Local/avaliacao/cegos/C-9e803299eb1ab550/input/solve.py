#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 problem."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class MILP:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append(terms)
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, argument, spec):
        """Select one closed segment; t is its local convex coordinate."""
        xs, vs = spec["nodes"], spec["values"]
        value = self.var(name)
        bs, ts = [], []
        for j in range(len(xs) - 1):
            bs.append(self.var(f"{name}_segment_{j}", binary=True))
            ts.append(self.var(f"{name}_fraction_{j}", 0, 1))
            self.row({ts[-1]: 1, bs[-1]: -1}, hi=0)
        self.eq({b: 1 for b in bs}, 1)
        xrow = {argument: 1}
        vrow = {value: 1}
        for j, (b, t) in enumerate(zip(bs, ts)):
            xrow[b] = -xs[j]
            xrow[t] = -(xs[j + 1] - xs[j])
            vrow[b] = -vs[j]
            vrow[t] = -(vs[j + 1] - vs[j])
        self.eq(xrow, 0)
        self.eq(vrow, 0)
        return value

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, a in row.items():
                if a:
                    rr.append(i); cc.append(j); vv.append(a)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names)); c[objective] = -1
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(a, self.row_lower, self.row_upper),
                    options={"mip_rel_gap": 1e-9})


def interpolate(x, spec):
    xs, ys = spec["nodes"], spec["values"]
    if x < xs[0] - 1e-7 or x > xs[-1] + 1e-7:
        raise ValueError("PWL argument outside public nodes")
    for j in range(len(xs) - 1):
        if x <= xs[j + 1] or j == len(xs) - 2:
            t = (min(max(x, xs[j]), xs[j + 1]) - xs[j]) / (xs[j + 1] - xs[j])
            return ys[j] + t * (ys[j + 1] - ys[j])


def build_and_solve(p, epsilon):
    m = MILP(); wells = p["wells"]
    dv = p["decision_variables"]
    q = {}
    for w in wells:
        lo, hi = ([dv["fixed"][w]] * 2 if w in dv["fixed"] else dv["domains"][w])
        q[w] = m.var("q_" + w, lo, hi)
    m.row({q[w]: 1 for w in wells}, hi=dv["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    pwls = p["pwl_functions"]
    own3 = m.var("own_INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    own2_3 = m.pwl("own2_INJECT3", own3, pwls["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, pwls["Q2"])

    r = {}; d = {}; clip = {}
    for w in wells:
        model = p["layer1_deficit_models"][w]
        d[w] = m.var("deficit_" + w)
        expr = {d[w]: 1}
        if model.get("own"):
            expr[q[w]] = -model["own"] / 20
        if model.get("Q"):
            expr[Q] = -model["Q"]
        if w == "INJECT3":
            expr[own2_3] = -model["own2"]
            expr[Q2] = -model["Q2"]
        m.eq(expr, model.get("intercept", 0) - 4 * model.get("own", 0))

        clip[w] = m.var("clip_" + w, lo=0)
        L, U = p["deficit_bounds"][w]
        if L == U == 0:
            m.eq({clip[w]: 1}, 0)
        else:
            active = m.var("positive_deficit_" + w, binary=True)
            # clip=max(d,0). The public bounds certify d<q for all
            # admissible q, so the upper clip at q is never reached.
            m.row({clip[w]: 1, d[w]: -1}, lo=0)
            m.row({clip[w]: 1, d[w]: -1, active: -L}, hi=-L)
            m.row({clip[w]: 1, active: -U}, hi=0)
        r[w] = m.var("r_" + w)
        m.eq({r[w]: 1, q[w]: -1, clip[w]: 1}, 0)

    ext = p.get("experimental_extension")
    regimes = {}
    if ext:
        T = ext["regime_threshold"]
        for w in ext["wells"]:
            lo, hi = dv["domains"][w]
            y = m.var("regime_" + w, binary=True)
            regimes[w] = y
            m.row({q[w]: 1, y: -(hi - T)}, hi=T)
            m.row({q[w]: 1, y: -(T - lo)}, lo=lo)
        m.row({y: 1 for y in regimes.values()}, hi=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])

    R = m.var("R"); Z = m.var("Z")
    m.eq({R: 1, **{r[w]: -1 for w in wells}}, 0)
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, pwls["Z2"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    F = m.var("FOPT")
    frow = {F: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        frow[r[w]] = -fc[f"r{i}"] / 20
    m.eq(frow, fc["intercept"] - 4 * sum(fc[f"r{i}"] for i in range(1, 9)))
    wc = p["layer2"]["FWIT"]["coefficients"]
    W = m.var("FWIT")
    m.eq({W: 1, Z: -wc["Z"]}, wc["intercept"])
    m.row({W: 1}, hi=epsilon)
    result = m.solve(F)
    if result.status != 0 or result.x is None:
        raise RuntimeError(f"MILP did not prove optimality: status={result.status}; {result.message}")

    x = result.x
    requested = {w: float(x[q[w]]) for w in wells}
    realized = {w: float(x[r[w]]) for w in wells}
    qsum = sum(requested.values()); Qv = (qsum - 600) / 20
    for w in wells:
        model = p["layer1_deficit_models"][w]
        own = (requested[w] - 80) / 20
        deficit = model.get("intercept", 0) + model.get("own", 0) * own + model.get("Q", 0) * Qv
        if w == "INJECT3":
            deficit += model["own2"] * interpolate(own, pwls["own2_INJECT3"])
            deficit += model["Q2"] * interpolate(Qv, pwls["Q2"])
        expected = requested[w] - min(max(deficit, 0), requested[w])
        if abs(realized[w] - expected) > 1e-5:
            raise RuntimeError(f"Clipping mismatch for {w}")
    Rv = sum(realized.values()); Zv = (Rv - 600) / 20
    Fv = fc["intercept"] + sum(fc[f"r{i}"] * (realized[w] - 80) / 20 for i, w in enumerate(wells, 1)) + fc["Z2"] * interpolate(Zv, pwls["Z2"])
    Wv = wc["intercept"] + wc["Z"] * Zv
    if abs(Fv - x[F]) > 1e-4 or abs(Wv - x[W]) > 1e-4 or Wv > epsilon + 1e-5:
        raise RuntimeError("Reported function or epsilon mismatch")
    output = {"status": "optimal", "epsilon_FWIT": epsilon,
              "requested": requested, "realized": realized, "R": Rv,
              "FOPT": Fv, "FWIT": Wv, "solver_gap": float(result.mip_gap)}
    if ext:
        output["regimes"] = {w: int(round(x[y])) for w, y in regimes.items()}
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    result = build_and_solve(p, args.epsilon)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
