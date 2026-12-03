#!/usr/bin/env python3
"""Exact mixed-integer representation of the public P2 piecewise-linear model."""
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
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        j = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(int(binary))
        return j

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({j: v for j, v in terms.items() if v != 0})
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def eq(self, terms, value=0):
        self.row(terms, value, value)

    def pwl(self, name, argument, table):
        """One selected segment and a continuous fraction on that segment."""
        xs, ys = table["nodes"], table["values"]
        if len(xs) != len(ys) or len(xs) < 2 or any(b <= a for a, b in zip(xs, xs[1:])):
            raise ValueError(f"Invalid PWL nodes: {name}")
        value = self.var(name)
        segments = [self.var(f"{name}_segment_{k}", binary=True) for k in range(len(xs)-1)]
        fractions = [self.var(f"{name}_fraction_{k}", 0, 1) for k in range(len(xs)-1)]
        self.eq({s: 1 for s in segments}, 1)
        for s, t in zip(segments, fractions):
            self.row({t: 1, s: -1}, hi=0)
        xrow, yrow = {argument: 1}, {value: 1}
        for k, (s, t) in enumerate(zip(segments, fractions)):
            xrow[s] = -xs[k]
            xrow[t] = -(xs[k+1] - xs[k])
            yrow[s] = -ys[k]
            yrow[t] = -(ys[k+1] - ys[k])
        self.eq(xrow)
        self.eq(yrow)
        return value

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                ii.append(i)
                jj.append(j)
                vv.append(v)
        matrix = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for j, v in objective.items():
            c[j] = -v / 1000.0
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix, self.row_lower, self.row_upper),
                    options={"mip_rel_gap": 1e-9})


def construct(p, epsilon):
    m = Model()
    wells = p["wells"]
    dv = p["decision_variables"]
    q = {}
    for w in wells:
        lo, hi = ([dv["fixed"][w]] * 2 if w in dv["fixed"] else dv["domains"][w])
        q[w] = m.var(f"q_{w}", lo, hi)
    m.row({q[w]: 1 for w in wells}, hi=dv["capacity_requested"])

    Q = m.var("Q")
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own_INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    own2 = m.pwl("own2_INJECT3", own3, p["pwl_functions"]["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, p["pwl_functions"]["Q2"])

    r = {}
    for w in wells:
        r[w] = m.var(f"r_{w}")
        co = p["layer1_deficit_models"][w]
        if not co:
            m.eq({r[w]: 1, q[w]: -1})
            continue
        d = m.var(f"deficit_{w}")
        terms = {d: 1, Q: -co.get("Q", 0), q[w]: -co.get("own", 0)/20}
        if w == "INJECT3":
            terms[own2] = -co["own2"]
            terms[Q2] = -co["Q2"]
        m.eq(terms, co.get("intercept", 0) - 4*co.get("own", 0))
        clipped = m.var(f"clipped_{w}")
        L, U = p["deficit_bounds"][w]
        # The public bounds are conservative; expand slightly for decimal rounding.
        L -= 1e-7
        U += 1e-7
        if U >= (dv["fixed"][w] if w in dv["fixed"] else dv["domains"][w][0]):
            raise ValueError(f"Cannot simplify upper clipping for {w}")
        positive = m.var(f"positive_deficit_{w}", binary=True)
        m.row({clipped: 1, d: -1}, lo=0)
        m.row({clipped: 1}, lo=0)
        m.row({clipped: 1, positive: -U}, hi=0)
        m.row({clipped: 1, d: -1, positive: -L}, hi=-L)
        m.eq({r[w]: 1, q[w]: -1, clipped: 1})

    R = m.var("R")
    m.eq({R: 1, **{r[w]: -1 for w in wells}})
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, p["pwl_functions"]["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    # Positive beta_Z makes this exactly equivalent to FWIT <= epsilon.
    m.row({Z: 1}, hi=(epsilon-fw["intercept"])/fw["Z"])

    regimes = {}
    if "experimental_extension" in p:
        e = p["experimental_extension"]
        threshold = e["regime_threshold"]
        for w in e["wells"]:
            lo, hi = dv["domains"][w]
            y = m.var(f"regime_{w}", binary=True)
            regimes[w] = y
            # y=0 => q<=T; y=1 => q>=T, with both possible at T.
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({j: 1 for j in regimes.values()}, hi=e["max_high_regimes"])
        m.row({q[w]: 1 for w in e["wells"]}, hi=e["group_capacity"])

    fc = p["layer2"]["FOPT"]["coefficients"]
    objective = {Z2: fc["Z2"]}
    for i, w in enumerate(wells, 1):
        objective[r[w]] = fc[f"r{i}"]/20
    return m, q, r, R, Z, Z2, regimes, objective


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    m, q, r, R, Z, Z2, regimes, obj = construct(p, args.epsilon)
    result = m.solve(obj)
    if result.status != 0 or result.x is None:
        raise RuntimeError(f"MILP failed: status={result.status}; {result.message}")
    x = result.x
    wells = p["wells"]
    fc = p["layer2"]["FOPT"]["coefficients"]
    fw = p["layer2"]["FWIT"]["coefficients"]
    fopt = fc["intercept"] + sum(fc[f"r{i}"]*(x[r[w]]-80)/20 for i, w in enumerate(wells, 1)) + fc["Z2"]*x[Z2]
    fwit = fw["intercept"] + fw["Z"]*x[Z]
    output = {"status": "optimal", "epsilon_FWIT": args.epsilon,
              "requested": {w: float(x[q[w]]) for w in wells},
              "realized": {w: float(x[r[w]]) for w in wells},
              "R": float(x[R]), "FOPT": float(fopt), "FWIT": float(fwit),
              "solver_gap": float(result.mip_gap)}
    if regimes:
        output["regimes"] = {w: int(round(x[j])) for w, j in regimes.items()}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
