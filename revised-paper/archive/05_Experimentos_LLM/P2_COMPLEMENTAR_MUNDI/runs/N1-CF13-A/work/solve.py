#!/usr/bin/env python3
"""Exact MILP for the public P2 instance. Requires SciPy and NumPy."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


HERE = Path(__file__).resolve().parent
DATA = HERE / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer = [], [], [], []
        self.rows, self.lo, self.hi = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lo)
        self.ub.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append(terms)
        self.lo.append(lo)
        self.hi.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, nodes, values):
        """One selected segment, with two local convex weights: exact graph."""
        y = self.var(name)
        seg = [self.var(f"{name}.segment.{j}", binary=True)
               for j in range(len(nodes) - 1)]
        left = [self.var(f"{name}.left.{j}", 0, 1)
                for j in range(len(seg))]
        right = [self.var(f"{name}.right.{j}", 0, 1)
                 for j in range(len(seg))]
        self.eq({s: 1 for s in seg}, 1)
        for s, a, b in zip(seg, left, right):
            self.eq({a: 1, b: 1, s: -1}, 0)
        xr = {x: 1}
        yr = {y: 1}
        for j, (a, b) in enumerate(zip(left, right)):
            xr[a], xr[b] = -nodes[j], -nodes[j + 1]
            yr[a], yr[b] = -values[j], -values[j + 1]
        self.eq(xr, 0)
        self.eq(yr, 0)
        return y

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                if value:
                    ii.append(i)
                    jj.append(j)
                    vv.append(value)
        matrix = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1
        result = milp(c, integrality=np.array(self.integer),
                      bounds=Bounds(self.lb, self.ub),
                      constraints=LinearConstraint(matrix, self.lo, self.hi),
                      options={"mip_rel_gap": 1e-9})
        return result


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    q, r, d, t, regime = {}, {}, {}, {}, {}
    for well in wells:
        if well in data["decision_variables"]["fixed"]:
            v = data["decision_variables"]["fixed"][well]
            q[well] = m.var(f"q.{well}", v, v)
        else:
            a, b = data["decision_variables"]["domains"][well]
            q[well] = m.var(f"q.{well}", a, b)
    m.row({v: 1 for v in q.values()}, hi=data["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    spec = data["pwl_functions"]["own2_INJECT3"]
    own3sq = m.pwl("own2.INJECT3", own3, spec["nodes"], spec["values"])
    spec = data["pwl_functions"]["Q2"]
    Qsq = m.pwl("Q2", Q, spec["nodes"], spec["values"])

    for well in wells:
        coeff = data["layer1_deficit_models"][well]
        d[well] = m.var(f"deficit.{well}")
        terms = {d[well]: 1}
        rhs = coeff.get("intercept", 0.0)
        if "Q" in coeff:
            terms[Q] = -coeff["Q"]
        if "Q2" in coeff:
            terms[Qsq] = -coeff["Q2"]
        if "own2" in coeff:
            terms[own3sq] = -coeff["own2"]
        if "own" in coeff:
            if well == "INJECT3":
                terms[own3] = -coeff["own"]
            else:
                # own=(q-80)/20, folded directly into this equality.
                terms[q[well]] = -coeff["own"] / 20
                rhs -= coeff["own"] * 80 / 20
        m.eq(terms, rhs)
        lower, upper = data["deficit_bounds"][well]
        if lower == upper == 0:
            t[well] = m.var(f"clipped_deficit.{well}", 0, 0)
            regime[well] = None
        else:
            t[well] = m.var(f"clipped_deficit.{well}", 0)
            regime[well] = m.var(f"regime.{well}", binary=True)
            # t=max(0,d), with valid M from public auxiliary deficit bounds.
            m.row({t[well]: 1, d[well]: -1}, lo=0)
            m.row({t[well]: 1, d[well]: -1,
                   regime[well]: max(0, -lower)}, hi=max(0, -lower))
            m.row({t[well]: 1, regime[well]: -max(0, upper)}, hi=0)
        r[well] = m.var(f"r.{well}")
        m.eq({r[well]: 1, q[well]: -1, t[well]: 1}, 0)

    R = m.var("R")
    m.eq({R: 1, **{v: -1 for v in r.values()}}, 0)
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    spec = data["pwl_functions"]["Z2"]
    Zsq = m.pwl("Z2", Z, spec["nodes"], spec["values"])

    fopt = m.var("FOPT")
    c = data["layer2"]["FOPT"]["coefficients"]
    terms = {fopt: 1, Zsq: -c["Z2"]}
    for i, well in enumerate(wells, 1):
        terms[r[well]] = -c[f"r{i}"] / 20
    m.eq(terms, c["intercept"] - sum(c[f"r{i}"] * 80 / 20 for i in range(1, 9)))

    fwit = m.var("FWIT")
    c = data["layer2"]["FWIT"]["coefficients"]
    m.eq({fwit: 1, Z: -c["Z"]}, c["intercept"])
    m.row({fwit: 1}, hi=epsilon)
    return m, q, r, R, fopt, fwit, regime


def run(epsilon):
    data = json.loads(DATA.read_text())
    m, q, r, R, fopt, fwit, regimes = build(data, epsilon)
    result = m.solve(fopt)
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(result.status, "error")
    answer = {"status": status, "epsilon_FWIT": epsilon,
              "requested": None, "realized": None, "R": None,
              "FOPT": None, "FWIT": None, "solver_gap": None}
    if result.x is not None:
        x = result.x
        answer.update(requested={w: float(x[j]) for w, j in q.items()},
                      realized={w: float(x[j]) for w, j in r.items()},
                      R=float(x[R]), FOPT=float(x[fopt]), FWIT=float(x[fwit]),
                      solver_gap=float(result.mip_gap) if result.mip_gap is not None else None,
                      regimes={w: int(round(x[j])) if j is not None else 0
                               for w, j in regimes.items()})
    return answer


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--epsilon", type=float, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    if not math.isfinite(args.epsilon):
        p.error("epsilon must be finite")
    try:
        result = run(args.epsilon)
    except Exception as exc:
        result = {"status": "error", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "error": str(exc)}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
