#!/usr/bin/env python3
"""Exact mixed-integer formulation of the public P2 surrogate model."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "shared/problema_p2_public.json").read_text())
WELLS = DATA["wells"]


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.lo, self.hi = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(int(binary))
        return k

    def row(self, coeffs, lo=-np.inf, hi=np.inf):
        row = {}
        for k, v in coeffs.items():
            row[k] = row.get(k, 0) + v
        self.rows.append(row)
        self.lo.append(lo)
        self.hi.append(hi)

    def eq(self, coeffs, value=0):
        self.row(coeffs, value, value)

    def pwl(self, name, argument):
        spec = DATA["pwl_functions"][name]
        x, y = spec["nodes"], spec["values"]
        n = len(x)
        lam = [self.var(f"{name}_lambda_{j}", 0, 1) for j in range(n)]
        seg = [self.var(f"{name}_segment_{j}", binary=True) for j in range(n-1)]
        out = self.var(name, min(y), max(y))
        self.eq({k: 1 for k in lam}, 1)
        self.eq({k: 1 for k in seg}, 1)
        self.eq({argument: 1, **{lam[j]: -x[j] for j in range(n)}})
        self.eq({out: 1, **{lam[j]: -y[j] for j in range(n)}})
        for j, k in enumerate(lam):
            self.row({k: 1, **({seg[j-1]: -1} if j else {}),
                      **({seg[j]: -1} if j < n-1 else {})}, hi=0)
        return out

    def solve(self, c):
        matrix = lil_matrix((len(self.rows), len(self.names)), dtype=float)
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                matrix[i, j] = value
        return milp(c=np.array(c), integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix.tocsr(), self.lo, self.hi),
                    options={"mip_rel_gap": 1e-9})


def interpolate(name, x):
    spec = DATA["pwl_functions"][name]
    nodes, values = spec["nodes"], spec["values"]
    if x < nodes[0] - 1e-7 or x > nodes[-1] + 1e-7:
        raise ValueError(f"{name} argument outside public interpolation nodes: {x}")
    return float(np.interp(np.clip(x, nodes[0], nodes[-1]), nodes, values))


def evaluate(q):
    total = sum(q.values())
    Q = (total - 600) / 20
    d = {}
    for i, w in enumerate(WELLS, 1):
        co = DATA["layer1_deficit_models"][w]
        own = (q[w] - 80) / 20
        d[w] = (co.get("intercept", 0) + co.get("own", 0)*own
                + co.get("Q", 0)*Q
                + co.get("own2", 0)*(interpolate("own2_INJECT3", own) if i == 3 else 0)
                + co.get("Q2", 0)*interpolate("Q2", Q))
    r = {w: q[w] - min(max(d[w], 0), q[w]) for w in WELLS}
    R = sum(r.values())
    Z = (R-600)/20
    f = DATA["layer2"]["FOPT"]["coefficients"]
    FOPT = f["intercept"] + sum(f[f"r{i}"]*(r[w]-80)/20 for i, w in enumerate(WELLS, 1)) + f["Z2"]*interpolate("Z2", Z)
    fw = DATA["layer2"]["FWIT"]["coefficients"]
    FWIT = fw["intercept"] + fw["Z"]*Z
    return r, R, FOPT, FWIT


def build_and_solve(epsilon):
    m = Model()
    q, r, d, t = {}, {}, {}, {}
    fixed = DATA["decision_variables"]["fixed"]
    domains = DATA["decision_variables"]["domains"]
    for w in WELLS:
        low, high = [fixed[w]]*2 if w in fixed else domains[w]
        q[w] = m.var(f"q_{w}", low, high)
        r[w] = m.var(f"r_{w}")
        d[w] = m.var(f"d_{w}")
        t[w] = m.var(f"clipped_deficit_{w}")
    m.row({v: 1 for v in q.values()}, hi=DATA["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own = m.var("own_INJECT3")
    m.eq({own: 20, q["INJECT3"]: -1}, -80)
    own2 = m.pwl("own2_INJECT3", own)
    Q2 = m.pwl("Q2", Q)
    for w in WELLS:
        co = DATA["layer1_deficit_models"][w]
        terms = {d[w]: 1, Q: -co.get("Q", 0), Q2: -co.get("Q2", 0)}
        if "own" in co:
            terms[q[w]] = -co["own"]/20
        if "own2" in co:
            terms[own2] = -co["own2"]
        m.eq(terms, co.get("intercept", 0) - 4*co.get("own", 0))
        L, U = DATA["deficit_bounds"][w]
        # U < minimum q, so clip(d, 0, q) = max(d, 0) throughout the domain.
        if U >= (fixed[w] if w in fixed else domains[w][0]):
            raise ValueError(f"Public deficit bound cannot certify upper clipping for {w}")
        if L == U == 0:
            m.eq({d[w]: 1})
            m.eq({t[w]: 1})
        else:
            b = m.var(f"positive_deficit_{w}", binary=True)
            m.row({t[w]: 1, d[w]: -1}, lo=0)
            m.row({t[w]: 1}, lo=0)
            m.row({t[w]: 1, d[w]: -1, b: -L}, hi=-L)
            m.row({t[w]: 1, b: -U}, hi=0)
        m.eq({r[w]: 1, q[w]: -1, t[w]: 1})
    R = m.var("R")
    m.eq({R: 1, **{v: -1 for v in r.values()}})
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z)
    f = DATA["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    terms = {FOPT: 1, Z2: -f["Z2"]}
    for i, w in enumerate(WELLS, 1):
        terms[r[w]] = -f[f"r{i}"]/20
    m.eq(terms, f["intercept"] - 4*sum(f[f"r{i}"] for i in range(1, 9)))
    fw = DATA["layer2"]["FWIT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.eq({FWIT: 1, Z: -fw["Z"]}, fw["intercept"])
    m.row({FWIT: 1}, hi=epsilon)
    extension = DATA.get("experimental_extension")
    regimes = {}
    if extension:
        threshold = extension["regime_threshold"]
        group = extension["wells"]
        for w in group:
            regimes[w] = m.var(f"regime_{w}", binary=True)
            low, high = domains[w]
            # y=0 permits q<=threshold; y=1 permits q>=threshold.
            m.row({q[w]: 1, regimes[w]: -(high-threshold)}, hi=threshold)
            m.row({q[w]: 1, regimes[w]: -(threshold-low)}, lo=low)
        m.row({regimes[w]: 1 for w in group}, hi=extension["max_high_regimes"])
        m.row({q[w]: 1 for w in group}, hi=extension["group_capacity"])
    objective = [0.0]*len(m.names)
    objective[FOPT] = -1
    result = m.solve(objective)
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(result.status, "error")
    out = {"status": status, "epsilon_FWIT": epsilon, "requested": None,
           "realized": None, "R": None, "FOPT": None, "FWIT": None,
           "solver_gap": None, "regimes": None}
    if result.x is not None:
        x = result.x
        requested = {w: float(x[q[w]]) for w in WELLS}
        realized, total, fopt, fwit = evaluate(requested)
        residual = max(abs(realized[w]-x[r[w]]) for w in WELLS)
        residual = max(residual, abs(fopt-x[FOPT]), abs(fwit-x[FWIT]))
        if residual > 1e-4 or fwit > epsilon + 1e-4:
            raise RuntimeError(f"Solver result violates public functions or epsilon: {residual}")
        out.update(requested=requested, realized=realized, R=total,
                   FOPT=fopt, FWIT=fwit,
                   solver_gap=float(result.mip_gap) if result.mip_gap is not None else None,
                   regimes={w: int(round(x[v])) for w, v in regimes.items()})
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    result = build_and_solve(args.epsilon)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
