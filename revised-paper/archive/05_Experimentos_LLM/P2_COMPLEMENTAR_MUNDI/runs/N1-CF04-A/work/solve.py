#!/usr/bin/env python3
"""Exact graph MILP for the public P2 instance (SciPy/HiGHS)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "shared/problema_p2_public.json").read_text())


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lb=-math.inf, ub=math.inf, binary=False):
        j = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lb)
        self.upper.append(1 if binary else ub)
        self.integer.append(int(binary))
        return j

    def row(self, terms, lb=-math.inf, ub=math.inf):
        self.rows.append({j: v for j, v in terms.items() if v})
        self.row_lb.append(lb)
        self.row_ub.append(ub)

    def equal(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, label, argument, table):
        """Convex weights on one selected adjacent pair; exact graph, including nodes."""
        nodes, values = table["nodes"], table["values"]
        n = len(nodes)
        y = self.var(label)
        lam = [self.var(f"{label}.lambda[{i}]", lb=0, ub=1) for i in range(n)]
        seg = [self.var(f"{label}.segment[{i}]", binary=True) for i in range(n - 1)]
        self.equal({j: 1 for j in lam}, 1)
        self.equal({j: 1 for j in seg}, 1)
        self.equal({argument: 1, **{lam[i]: -nodes[i] for i in range(n)}}, 0)
        self.equal({y: 1, **{lam[i]: -values[i] for i in range(n)}}, 0)
        for i, j in enumerate(lam):
            terms = {j: 1}
            if i:
                terms[seg[i - 1]] = -1
            if i < n - 1:
                terms[seg[i]] = -1
            self.row(terms, ub=0)
        return y

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                rr.append(i); cc.append(j); vv.append(value)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for j, value in objective.items():
            c[j] = value
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix, self.row_lb, self.row_ub),
                    options={"mip_rel_gap": 1e-9})


def build(epsilon):
    p = DATA
    m = Model()
    wells = p["wells"]
    q = {}
    for w in wells:
        if w in p["decision_variables"]["fixed"]:
            v = p["decision_variables"]["fixed"][w]
            q[w] = m.var(f"q.{w}", v, v)
        else:
            lo, hi = p["decision_variables"]["domains"][w]
            q[w] = m.var(f"q.{w}", lo, hi)
    m.row({j: 1 for j in q.values()}, ub=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.equal({Q: 20, **{j: -1 for j in q.values()}}, -600)
    own3 = m.var("own.INJECT3")
    m.equal({own3: 20, q["INJECT3"]: -1}, -80)
    own3p = m.pwl("PWL.own2_INJECT3", own3, p["pwl_functions"]["own2_INJECT3"])
    q2p = m.pwl("PWL.Q2", Q, p["pwl_functions"]["Q2"])

    d, t, r, regime = {}, {}, {}, {}
    for w in wells:
        r[w] = m.var(f"r.{w}")
        coeff = p["layer1_deficit_models"][w]
        if not coeff:
            m.equal({r[w]: 1, q[w]: -1}, 0)
            continue
        d[w] = m.var(f"deficit.{w}")  # Free: auxiliary bounds are never imposed on d.
        terms = {d[w]: 1, Q: -coeff.get("Q", 0), q[w]: -coeff.get("own", 0) / 20,
                 own3p: -coeff.get("own2", 0), q2p: -coeff.get("Q2", 0)}
        rhs = coeff.get("intercept", 0) - 4 * coeff.get("own", 0)
        m.equal(terms, rhs)
        L, U = p["deficit_bounds"][w]
        # Public U < minimum q: clip(d,0,q) = max(d,0) throughout the domain.
        qlo = (p["decision_variables"]["fixed"].get(w) or
               p["decision_variables"]["domains"][w][0])
        if not U < qlo:
            raise ValueError(f"Upper clipping branch requires a formulation for {w}")
        t[w] = m.var(f"clipped.{w}", lb=0)
        regime[w] = m.var(f"regime.{w}", binary=True)
        m.equal({r[w]: 1, q[w]: -1, t[w]: 1}, 0)
        m.row({t[w]: 1, d[w]: -1}, lb=0)
        m.row({t[w]: 1, d[w]: -1, regime[w]: -L}, ub=-L)
        m.row({t[w]: 1, regime[w]: -U}, ub=0)

    Z = m.var("Z")
    m.equal({Z: 20, **{j: -1 for j in r.values()}}, -600)
    z2p = m.pwl("PWL.Z2", Z, p["pwl_functions"]["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    m.row({Z: 1}, ub=(epsilon - fw["intercept"]) / fw["Z"])
    fo = p["layer2"]["FOPT"]["coefficients"]
    objective = {r[w]: -fo[f"r{i}"] / 20 / 1000 for i, w in enumerate(wells, 1)}
    objective[z2p] = -fo["Z2"] / 1000
    return m, objective, q, r, d, regime, Z, z2p


def evaluate(epsilon):
    m, objective, q, r, d, regime, Z, z2p = build(epsilon)
    sol = m.solve(objective)
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(sol.status, "error")
    out = {"status": status, "epsilon_FWIT": epsilon, "requested": None,
           "realized": None, "R": None, "FOPT": None, "FWIT": None,
           "solver_gap": None}
    if sol.x is None:
        out["message"] = sol.message
        return out
    x = sol.x
    requested = {w: float(x[j]) for w, j in q.items()}
    realized = {w: float(x[j]) for w, j in r.items()}
    R = sum(realized.values())
    z = (R - 600) / 20
    fo = DATA["layer2"]["FOPT"]["coefficients"]
    fw = DATA["layer2"]["FWIT"]["coefficients"]
    FOPT = fo["intercept"] + sum(fo[f"r{i}"] * (realized[w] - 80) / 20
                                   for i, w in enumerate(DATA["wells"], 1)) + fo["Z2"] * x[z2p]
    FWIT = fw["intercept"] + fw["Z"] * z
    gap = getattr(sol, "mip_gap", None)
    out.update(requested=requested, realized=realized, R=R, FOPT=float(FOPT),
               FWIT=float(FWIT), solver_gap=float(gap) if gap is not None and math.isfinite(gap) else None,
               regimes={w: int(round(x[regime[w]])) if w in regime else 0 for w in DATA["wells"]})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epsilon", type=float, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error("--epsilon must be finite")
    try:
        result = evaluate(args.epsilon)
    except Exception as exc:
        result = {"status": "error", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "message": f"{type(exc).__name__}: {exc}"}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if result["status"] not in ("optimal", "infeasible"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
