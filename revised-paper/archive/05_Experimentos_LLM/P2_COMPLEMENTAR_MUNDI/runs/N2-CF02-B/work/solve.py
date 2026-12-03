#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 problem."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append(terms)
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def equal(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, label, argument, spec):
        """One active interval; t_j is its fractional distance from left node."""
        xs, vs = spec["nodes"], spec["values"]
        assert len(xs) == len(vs) and all(a < b for a, b in zip(xs, xs[1:]))
        value = self.var(label)
        active = [self.var(f"{label}.segment.{j}", binary=True) for j in range(len(xs)-1)]
        frac = [self.var(f"{label}.fraction.{j}", lo=0) for j in range(len(xs)-1)]
        self.equal({k: 1 for k in active}, 1)
        for t, s in zip(frac, active):
            self.row({t: 1, s: -1}, hi=0)
        xrow, vrow = {argument: 1}, {value: 1}
        for j, (s, t) in enumerate(zip(active, frac)):
            xrow[s] = -xs[j]
            xrow[t] = -(xs[j+1]-xs[j])
            vrow[s] = -vs[j]
            vrow[t] = -(vs[j+1]-vs[j])
        self.equal(xrow, 0)
        self.equal(vrow, 0)
        return value

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for k, value in row.items():
                if value:
                    rr.append(i); cc.append(k); vv.append(value)
        matrix = coo_array((np.array(vv, dtype=float),
                            (np.array(rr, dtype=np.int32), np.array(cc, dtype=np.int32))),
                           shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1
        return milp(c, integrality=np.asarray(self.integer, dtype=np.int32),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix, self.row_lower, self.row_upper),
                    options={"mip_rel_gap": 1e-9})


def construct(p, epsilon):
    m = Model()
    wells = p["wells"]
    fixed = p["decision_variables"]["fixed"]
    domains = p["decision_variables"]["domains"]
    q = {w: m.var("q."+w, *( [fixed[w], fixed[w]] if w in fixed else domains[w])) for w in wells}
    m.row({q[w]: 1 for w in wells}, hi=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.equal({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own.INJECT3")
    m.equal({own3: 20, q["INJECT3"]: -1}, -80)
    own2 = m.pwl("own2.INJECT3", own3, p["pwl_functions"]["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, p["pwl_functions"]["Q2"])

    r = {}
    for w in wells:
        if not p["layer1_deficit_models"][w]:
            r[w] = q[w]
            continue
        coef = p["layer1_deficit_models"][w]
        d = m.var("deficit."+w)
        drow = {d: 1, q[w]: -coef.get("own", 0)/20,
                Q: -coef.get("Q", 0)}
        if w == "INJECT3":
            drow[own2] = -coef["own2"]
            drow[Q2] = -coef["Q2"]
        m.equal(drow, coef.get("intercept", 0)-4*coef.get("own", 0))
        clip = m.var("clip."+w, lo=0)
        positive = m.var("positive."+w, binary=True)
        # Bounds are used only as valid Big-M coefficients, never on d or r.
        dlo, dhi = p["deficit_bounds"][w]
        Mneg, Mpos = max(0, -dlo)+1e-7, max(0, dhi)+1e-7
        m.row({clip: 1, d: -1}, lo=0)
        m.row({clip: 1, d: -1, positive: Mneg}, hi=Mneg)
        m.row({clip: 1, positive: -Mpos}, hi=0)
        r[w] = m.var("r."+w)
        m.equal({r[w]: 1, q[w]: -1, clip: 1}, 0)

    Z = m.var("Z")
    m.equal({Z: 20, **{r[w]: -1 for w in wells}}, -600)
    Z2 = m.pwl("Z2", Z, p["pwl_functions"]["Z2"])
    fw_coef = p["layer2"]["FWIT"]["coefficients"]
    fw = m.var("FWIT")
    m.equal({fw: 1, Z: -fw_coef["Z"]}, fw_coef["intercept"])
    m.row({fw: 1}, hi=epsilon)
    fc = p["layer2"]["FOPT"]["coefficients"]
    fo = m.var("FOPT")
    frow = {fo: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        beta = fc[f"r{i}"]
        frow[r[w]] = frow.get(r[w], 0)-beta/20
    m.equal(frow, fc["intercept"]-4*sum(fc[f"r{i}"] for i in range(1, len(wells)+1)))

    ext = p.get("experimental_extension")
    regimes = {}
    if ext:
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            regimes[w] = m.var("regime."+w, binary=True)
            lo, hi = domains[w]
            y = regimes[w]
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({regimes[w]: 1 for w in ext["wells"]}, hi=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    return m, q, r, regimes, fo, fw


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(DATA.read_text())
    m, q, r, regimes, fo, fw = construct(p, args.epsilon)
    result = m.solve(fo)
    if result.x is None:
        output = {"status": "infeasible" if result.status == 2 else "solver_error",
                  "epsilon_FWIT": args.epsilon, "requested": {}, "realized": {},
                  "R": None, "FOPT": None, "FWIT": None, "solver_gap": None}
        if regimes:
            output["regimes"] = {}
    else:
        x = result.x
        output = {"status": "optimal" if result.status == 0 else "feasible",
                  "epsilon_FWIT": args.epsilon,
                  "requested": {w: float(x[k]) for w, k in q.items()},
                  "realized": {w: float(x[k]) for w, k in r.items()},
                  "R": float(sum(x[k] for k in r.values())), "FOPT": float(x[fo]),
                  "FWIT": float(x[fw]), "solver_gap": float(result.mip_gap)}
        if regimes:
            output["regimes"] = {w: int(round(x[k])) for w, k in regimes.items()}
    args.output.write_text(json.dumps(output, indent=2)+"\n")


if __name__ == "__main__":
    main()
