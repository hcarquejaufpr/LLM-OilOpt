#!/usr/bin/env python3
"""Exact MILP for the public P2 piecewise-linear optimization problem."""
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
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lo)
        self.ub.append(1 if binary else hi)
        self.integrality.append(int(binary))
        return k

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.row_lb.append(lo)
        self.row_ub.append(hi)

    def eq(self, terms, rhs=0):
        self.row(terms, rhs, rhs)

    def solve(self, objective):
        ri, ci, val = [], [], []
        for i, row in enumerate(self.rows):
            for j, a in row.items():
                ri.append(i)
                ci.append(j)
                val.append(a)
        A = coo_matrix((val, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for k, v in objective.items():
            c[k] = v
        return milp(c, integrality=np.array(self.integrality),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(A, self.row_lb, self.row_ub),
                    options={"mip_rel_gap": 1e-9})


def add(terms, key, value):
    terms[key] = terms.get(key, 0) + value


def pwl(m, name, x, spec):
    """Disaggregated segment graph: exactly one selected segment."""
    nodes, values = spec["nodes"], spec["values"]
    y = m.var(name + "_value")
    selected, offsets = [], []
    for j in range(len(nodes) - 1):
        selected.append(m.var(f"{name}_segment_{j}", binary=True))
        offsets.append(m.var(f"{name}_offset_{j}", 0, 1))
        m.row({offsets[-1]: 1, selected[-1]: -1}, hi=0)
    m.eq({j: 1 for j in selected}, 1)
    xr = {x: 1}
    yr = {y: 1}
    for j, (b, t) in enumerate(zip(selected, offsets)):
        add(xr, b, -nodes[j])
        add(xr, t, -(nodes[j + 1] - nodes[j]))
        add(yr, b, -values[j])
        add(yr, t, -(values[j + 1] - values[j]))
    m.eq(xr)
    m.eq(yr)
    return y


def build(epsilon):
    p = DATA
    m = Model()
    wells = p["wells"]
    q, r = {}, {}
    for w in wells:
        if w in p["decision_variables"]["fixed"]:
            v = p["decision_variables"]["fixed"][w]
            q[w] = m.var("q_" + w, v, v)
        else:
            lo, hi = p["decision_variables"]["domains"][w]
            q[w] = m.var("q_" + w, lo, hi)
        r[w] = m.var("r_" + w)
    m.row({q[w]: 1 for w in wells}, hi=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own_INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    own2 = pwl(m, "own2_INJECT3", own3, p["pwl_functions"]["own2_INJECT3"])
    Q2 = pwl(m, "Q2", Q, p["pwl_functions"]["Q2"])

    for w in wells:
        coef = p["layer1_deficit_models"][w]
        d = m.var("deficit_" + w)
        expr = {d: 1}
        if "own" in coef:
            add(expr, q[w], -coef["own"] / 20)
        if "Q" in coef:
            add(expr, Q, -coef["Q"])
        if w == "INJECT3":
            add(expr, own2, -coef["own2"])
            add(expr, Q2, -coef["Q2"])
        m.eq(expr, coef.get("intercept", 0) - coef.get("own", 0) * 4)
        lo, hi = p["deficit_bounds"][w]
        if lo == hi == 0:
            m.eq({r[w]: 1, q[w]: -1})
            continue
        # These constants relax the inactive inequalities; they are not bounds on d.
        m_neg = max(0, -lo) + 1e-7
        m_pos = max(0, hi) + 1e-7
        clip = m.var("positive_deficit_" + w, 0)
        active = m.var("positive_branch_" + w, binary=True)
        m.eq({r[w]: 1, q[w]: -1, clip: 1})
        m.row({clip: 1, d: -1}, lo=0)
        m.row({clip: 1, d: -1, active: m_neg}, hi=m_neg)
        m.row({clip: 1, active: -m_pos}, hi=0)

    R = m.var("R")
    m.eq({R: 1, **{r[w]: -1 for w in wells}})
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = pwl(m, "Z2", Z, p["pwl_functions"]["Z2"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    expr = {FOPT: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        add(expr, r[w], -fc[f"r{i}"] / 20)
    m.eq(expr, fc["intercept"] - 4 * sum(fc[f"r{i}"] for i in range(1, 9)))
    fw = p["layer2"]["FWIT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.eq({FWIT: 1, Z: -fw["Z"]}, fw["intercept"])
    m.row({FWIT: 1}, hi=epsilon)

    regimes = {}
    if "experimental_extension" in p:
        ext = p["experimental_extension"]
        for w in ext["wells"]:
            b = m.var("regime_" + w, binary=True)
            regimes[w] = b
            if w in p["decision_variables"]["fixed"]:
                lo = hi = p["decision_variables"]["fixed"][w]
            else:
                lo, hi = p["decision_variables"]["domains"][w]
            threshold = ext["regime_threshold"]
            m.row({q[w]: 1, b: -(hi - threshold)}, hi=threshold)
            m.row({q[w]: 1, b: -(threshold - lo)}, lo=lo)
        m.row({b: 1 for b in regimes.values()}, hi=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    return m, q, r, R, FOPT, FWIT, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    m, q, r, R, FOPT, FWIT, regimes = build(args.epsilon)
    result = m.solve({FOPT: -1})
    out = {"status": "optimal" if result.status == 0 else "infeasible" if result.status == 2 else "solver_error",
           "epsilon_FWIT": args.epsilon, "requested": {}, "realized": {},
           "R": None, "FOPT": None, "FWIT": None,
           "solver_gap": float(result.mip_gap) if getattr(result, "mip_gap", None) is not None else None}
    if result.x is not None:
        out["requested"] = {w: float(result.x[j]) for w, j in q.items()}
        out["realized"] = {w: float(result.x[j]) for w, j in r.items()}
        out["R"] = float(result.x[R])
        out["FOPT"] = float(result.x[FOPT])
        out["FWIT"] = float(result.x[FWIT])
        if regimes:
            out["regimes"] = {w: int(round(result.x[j])) for w, j in regimes.items()}
    args.output.write_text(json.dumps(out, indent=2) + "\n")
    if result.status != 0:
        raise SystemExit(f"MILP status {result.status}: {result.message}")


if __name__ == "__main__":
    main()
