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


class Model:
    def __init__(self):
        self.names, self.lo, self.hi, self.integer = [], [], [], []
        self.rows, self.rlo, self.rhi = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lo.append(0 if binary else lo)
        self.hi.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.rlo.append(lo)
        self.rhi.append(hi)

    def eq(self, terms, rhs=0):
        self.row(terms, rhs, rhs)

    def indicated(self, terms, b, low, high):
        """Enforce low <= terms <= high when b=1; use valid M otherwise."""
        # Bound the inactive expression using only public auxiliary intervals.
        a, z = 0.0, 0.0
        for idx, coeff in terms.items():
            l, u = self.interval[idx]
            a += coeff * (l if coeff >= 0 else u)
            z += coeff * (u if coeff >= 0 else l)
        if math.isfinite(high):
            m = max(0.0, z - high) + 1e-9
            self.row({**terms, b: m}, hi=high + m)
        if math.isfinite(low):
            m = max(0.0, low - a) + 1e-9
            self.row({**terms, b: -m}, lo=low - m)

    def pwl(self, tag, x, nodes, values):
        """One active segment, with a continuous local interpolation fraction."""
        y = self.var(tag + "_value")
        bs, ts = [], []
        for j in range(len(nodes) - 1):
            b = self.var(f"{tag}_segment_{j}", binary=True)
            t = self.var(f"{tag}_fraction_{j}", lo=0, hi=1)
            self.row({t: 1, b: -1}, hi=0)
            bs.append(b)
            ts.append(t)
        self.eq({b: 1 for b in bs}, 1)
        xr = {x: 1}
        yr = {y: 1}
        for j, (b, t) in enumerate(zip(bs, ts)):
            xr[b] = -nodes[j]
            xr[t] = -(nodes[j + 1] - nodes[j])
            yr[b] = -values[j]
            yr[t] = -(values[j + 1] - values[j])
        self.eq(xr)
        self.eq(yr)
        return y

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for j, row in enumerate(self.rows):
            for i, val in row.items():
                rr.append(j); cc.append(i); vv.append(val)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1 / 1000  # positive scaling preserves the optimum
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lo, self.hi),
                    constraints=LinearConstraint(matrix, self.rlo, self.rhi),
                    options={"mip_rel_gap": 1e-9, "time_limit": 100.0})


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    dv = p["decision_variables"]
    q, r, d = {}, {}, {}
    # interval is used only in Big-M calculations, never as a variable bound.
    m.interval = {}
    for w in wells:
        l, u = (dv["domains"][w] if w in dv["domains"]
                else [dv["fixed"][w]] * 2)
        q[w] = m.var("q_" + w, l, u)
        r[w] = m.var("r_" + w, 0, u)
        d[w] = m.var("deficit_" + w)
        m.interval[q[w]] = (l, u)
        m.interval[r[w]] = (0, u)
        m.interval[d[w]] = tuple(p["deficit_bounds"][w])
    m.row({q[w]: 1 for w in wells}, hi=dv["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own_INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    pf = p["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", own3, **{k: pf["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = m.pwl("Q2", Q, **{k: pf["Q2"][k] for k in ("nodes", "values")})
    for w in wells:
        coeff = p["layer1_deficit_models"][w]
        # d = intercept + own*(q-80)/20 + Q*Q + PWL terms.
        row = {d[w]: 1}
        if "own" in coeff:
            row[q[w]] = -coeff["own"] / 20
        if "Q" in coeff:
            row[Q] = -coeff["Q"]
        if "own2" in coeff:
            row[own2] = -coeff["own2"]
        if "Q2" in coeff:
            row[Q2] = -coeff["Q2"]
        m.eq(row, coeff.get("intercept", 0) - coeff.get("own", 0) * 4)
        # Three exact branches of r=q-clip(d,0,q). Their union is the graph.
        b0 = m.var("clip_nonpositive_" + w, binary=True)
        b1 = m.var("clip_middle_" + w, binary=True)
        b2 = m.var("clip_above_q_" + w, binary=True)
        m.eq({b0: 1, b1: 1, b2: 1}, 1)
        m.indicated({d[w]: 1}, b0, -np.inf, 0)
        m.indicated({r[w]: 1, q[w]: -1}, b0, 0, 0)
        m.indicated({d[w]: 1}, b1, 0, np.inf)
        m.indicated({d[w]: 1, q[w]: -1}, b1, -np.inf, 0)
        m.indicated({r[w]: 1, q[w]: -1, d[w]: 1}, b1, 0, 0)
        m.indicated({d[w]: 1, q[w]: -1}, b2, 0, np.inf)
        m.indicated({r[w]: 1}, b2, 0, 0)
    R = m.var("R")
    m.eq({R: 1, **{r[w]: -1 for w in wells}})
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, **{k: pf["Z2"][k] for k in ("nodes", "values")})
    fc = p["layer2"]["FOPT"]["coefficients"]
    fopt = m.var("FOPT")
    frow = {fopt: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        frow[r[w]] = -fc[f"r{i}"] / 20
    m.eq(frow, fc["intercept"] - sum(fc[f"r{i}"] * 4 for i in range(1, 9)))
    fw = p["layer2"]["FWIT"]["coefficients"]
    fwit = m.var("FWIT")
    m.eq({fwit: 1, Z: -fw["Z"]}, fw["intercept"])
    m.row({fwit: 1}, hi=epsilon)
    regimes = {}
    if "experimental_extension" in p:
        e = p["experimental_extension"]
        t = e["regime_threshold"]
        for w in e["wells"]:
            l, u = dv["domains"][w]
            y = m.var("regime_" + w, binary=True)
            regimes[w] = y
            m.row({q[w]: 1, y: -(u - t)}, hi=t)
            m.row({q[w]: 1, y: -(t - l)}, lo=l)
        m.row({regimes[w]: 1 for w in regimes}, hi=e["max_high_regimes"])
        m.row({q[w]: 1 for w in regimes}, hi=e["group_capacity"])
    return m, (q, r, R, fopt, fwit, regimes)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    m, (q, r, R, fopt, fwit, regimes) = build(p, args.epsilon)
    result = m.solve(fopt)
    if result.x is None:
        payload = {"status": "infeasible" if result.status == 2 else "error",
                   "epsilon_FWIT": args.epsilon, "requested": {}, "realized": {},
                   "R": None, "FOPT": None, "FWIT": None, "solver_gap": None}
        if regimes:
            payload["regimes"] = {}
    else:
        v = result.x
        payload = {"status": "optimal" if result.status == 0 else "limit",
                   "epsilon_FWIT": args.epsilon,
                   "requested": {w: float(v[i]) for w, i in q.items()},
                   "realized": {w: float(v[i]) for w, i in r.items()},
                   "R": float(v[R]), "FOPT": float(v[fopt]),
                   "FWIT": float(v[fwit]), "solver_gap": float(result.mip_gap)}
        if regimes:
            payload["regimes"] = {w: int(round(v[i])) for w, i in regimes.items()}
    args.output.write_text(json.dumps(payload, indent=2) + "\n")
    if result.status != 0:
        raise SystemExit(f"MILP did not reach optimality: {result.message}")


if __name__ == "__main__":
    main()
