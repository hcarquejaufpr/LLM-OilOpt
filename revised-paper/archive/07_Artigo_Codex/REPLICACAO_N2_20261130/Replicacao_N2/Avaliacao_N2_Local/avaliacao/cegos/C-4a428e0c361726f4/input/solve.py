#!/usr/bin/env python3
"""Exact mixed-integer linear model of the public P2 specification."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array


ROOT = Path(__file__).resolve().parent
SPEC = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer, self.cost = [], [], [], [], []
        self.rows, self.row_lo, self.row_hi = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False, cost=0.0):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        self.cost.append(cost)
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({k: v for k, v in terms.items() if v != 0})
        self.row_lo.append(lo)
        self.row_hi.append(hi)

    def equal(self, terms, value=0.0):
        self.row(terms, value, value)

    def pwl(self, label, argument, table):
        """One active segment; local interpolation fraction in [0,1]."""
        xs, ys = table["nodes"], table["values"]
        value = self.var(label)
        active = [self.var(f"{label}.segment.{j}", binary=True) for j in range(len(xs)-1)]
        fraction = [self.var(f"{label}.fraction.{j}", lo=0, hi=1) for j in range(len(xs)-1)]
        self.equal({k: 1 for k in active}, 1)
        for b, t in zip(active, fraction):
            self.row({t: 1, b: -1}, hi=0)
        self.equal({argument: 1, **{b: -xs[j] for j, b in enumerate(active)},
                    **{t: -(xs[j+1]-xs[j]) for j, t in enumerate(fraction)}})
        self.equal({value: 1, **{b: -ys[j] for j, b in enumerate(active)},
                    **{t: -(ys[j+1]-ys[j]) for j, t in enumerate(fraction)}})
        return value

    def clipped_realized(self, label, requested, deficit, qlo, qhi, dlo, dhi):
        """c=max(d,0), h=min(c,q), r=q-h, using valid interval M values."""
        cup = max(0.0, dhi)
        c = self.var(label + ".positive_deficit", lo=0, hi=cup)
        b = self.var(label + ".deficit_positive", binary=True)
        self.row({c: 1, deficit: -1}, lo=0)
        self.row({c: 1, deficit: -1, b: max(0.0, -dlo)}, hi=max(0.0, -dlo))
        self.row({c: 1, b: -cup}, hi=0)
        h = self.var(label + ".clipped_deficit", lo=0, hi=cup)
        a = self.var(label + ".below_requested", binary=True)
        self.row({h: 1, c: -1}, hi=0)
        self.row({h: 1, requested: -1}, hi=0)
        self.row({h: 1, c: -1, a: -max(0.0, cup-qlo)}, lo=-max(0.0, cup-qlo))
        self.row({h: 1, requested: -1, a: qhi}, lo=0)
        realized = self.var(label + ".realized")
        self.equal({realized: 1, requested: -1, h: 1})
        return realized

    def solve(self):
        ri, ci, data = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                ri.append(i); ci.append(j); data.append(v)
        matrix = coo_array((np.array(data, dtype=float),
                            (np.array(ri, dtype=np.int32), np.array(ci, dtype=np.int32))),
                           shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.array(self.cost), integrality=np.array(self.integer, dtype=np.int32),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix, self.row_lo, self.row_hi),
                    options={"mip_rel_gap": 1e-9})


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    dv = p["decision_variables"]
    q = {}
    for w in wells:
        lo, hi = ([dv["fixed"][w]] * 2 if w in dv["fixed"] else dv["domains"][w])
        q[w] = m.var(w + ".requested", lo, hi)
    m.row({q[w]: 1 for w in wells}, hi=dv["capacity_requested"])
    Q = m.var("Q")
    m.equal({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("INJECT3.own")
    m.equal({own3: 20, q["INJECT3"]: -1}, -80)
    pw = p["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", own3, pw["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, pw["Q2"])
    r = {}
    for w in wells:
        co = p["layer1_deficit_models"][w]
        d = m.var(w + ".deficit")
        terms = {d: 1, Q: -co.get("Q", 0)}
        intercept = co.get("intercept", 0) - 4*co.get("own", 0)
        terms[q[w]] = -co.get("own", 0)/20
        if w == "INJECT3":
            terms[own2] = -co["own2"]
            terms[Q2] = -co["Q2"]
        m.equal(terms, intercept)
        dlo, dhi = p["deficit_bounds"][w]
        qlo, qhi = ([dv["fixed"][w]] * 2 if w in dv["fixed"] else dv["domains"][w])
        r[w] = m.clipped_realized(w, q[w], d, qlo, qhi, dlo, dhi)
    R = m.var("R")
    m.equal({R: 1, **{r[w]: -1 for w in wells}})
    Z = m.var("Z")
    m.equal({Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, pw["Z2"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    f = m.var("FOPT", cost=-1)
    terms = {f: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        terms[r[w]] = -fc[f"r{i}"]/20
    m.equal(terms, fc["intercept"] - 4*sum(fc[f"r{i}"] for i in range(1, 9)))
    wc = p["layer2"]["FWIT"]["coefficients"]
    fw = m.var("FWIT")
    m.equal({fw: 1, Z: -wc["Z"]}, wc["intercept"])
    m.row({fw: 1}, hi=epsilon)
    regimes = {}
    if "experimental_extension" in p:
        ext = p["experimental_extension"]
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            y = m.var(w + ".regime", binary=True)
            regimes[w] = y
            lo, hi = dv["domains"][w]
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({regimes[w]: 1 for w in ext["wells"]}, hi=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    return m, q, r, R, f, fw, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(SPEC.read_text())
    m, q, r, R, f, fw, regimes = build(p, args.epsilon)
    result = m.solve()
    if result.x is None or result.status != 0:
        raise RuntimeError(f"MILP did not reach optimality: status={result.status}, {result.message}")
    x = result.x
    answer = {"status": "optimal", "epsilon_FWIT": args.epsilon,
              "requested": {w: float(x[k]) for w, k in q.items()},
              "realized": {w: float(x[k]) for w, k in r.items()},
              "R": float(x[R]), "FOPT": float(x[f]), "FWIT": float(x[fw]),
              "solver_gap": float(result.mip_gap),
              "regimes": {w: int(round(x[k])) for w, k in regimes.items()}}
    args.output.write_text(json.dumps(answer, indent=2) + "\n")


if __name__ == "__main__":
    main()
