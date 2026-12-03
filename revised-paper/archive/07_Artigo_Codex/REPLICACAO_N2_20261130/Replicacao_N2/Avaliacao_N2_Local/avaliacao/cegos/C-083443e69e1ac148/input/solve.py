#!/usr/bin/env python3
"""Exact mixed-integer linear model of the public P2 problem."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
PROBLEM = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.lows, self.highs = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, integer=False):
        idx = len(self.names)
        self.names.append(name)
        self.lb.append(lo)
        self.ub.append(hi)
        self.integrality.append(int(integer))
        return idx

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.lows.append(lo)
        self.highs.append(hi)

    def eq(self, terms, value=0):
        self.row(terms, value, value)

    def le(self, terms, value):
        self.row(terms, hi=value)

    def ge(self, terms, value):
        self.row(terms, lo=value)

    def solve(self, objective):
        ri, ci, data = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                ri.append(i)
                ci.append(j)
                data.append(v)
        matrix = coo_matrix((data, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        costs = np.zeros(len(self.names))
        costs[objective] = -1
        return milp(costs, integrality=np.array(self.integrality),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(matrix, self.lows, self.highs),
                    options={"mip_rel_gap": 1e-9})


def pwl(m, name, argument, definition):
    """Exact segment-disjunction graph: one segment and one fraction on it."""
    xs, ys = definition["nodes"], definition["values"]
    value = m.var(name)
    selectors, fractions = [], []
    for j in range(len(xs) - 1):
        b = m.var(f"{name}_segment_{j}", 0, 1, True)
        t = m.var(f"{name}_fraction_{j}", 0, 1)
        m.le({t: 1, b: -1}, 0)
        selectors.append(b)
        fractions.append(t)
    m.eq({b: 1 for b in selectors}, 1)
    argrow, valrow = {argument: 1}, {value: 1}
    for j, (b, t) in enumerate(zip(selectors, fractions)):
        argrow[b] = -xs[j]
        argrow[t] = -(xs[j + 1] - xs[j])
        valrow[b] = -ys[j]
        valrow[t] = -(ys[j + 1] - ys[j])
    m.eq(argrow)
    m.eq(valrow)
    return value


def build(problem, epsilon):
    m = Model()
    wells = problem["wells"]
    dv = problem["decision_variables"]
    q = {}
    for w in wells:
        if w in dv["fixed"]:
            v = dv["fixed"][w]
            q[w] = m.var("q_" + w, v, v)
        else:
            lo, hi = dv["domains"][w]
            q[w] = m.var("q_" + w, lo, hi)
    m.le({v: 1 for v in q.values()}, dv["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    features = problem["pwl_functions"]
    Q2 = pwl(m, "Q2", Q, features["Q2"])
    own3 = m.var("own_INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    own2 = pwl(m, "own2_INJECT3", own3, features["own2_INJECT3"])

    r = {}
    for w in wells:
        coeff = problem["layer1_deficit_models"][w]
        d = m.var("deficit_" + w)
        own = m.var("own_" + w) if w != "INJECT3" else own3
        if w != "INJECT3":
            m.eq({own: 20, q[w]: -1}, -80)
        terms = {d: 1, own: -coeff.get("own", 0), Q: -coeff.get("Q", 0)}
        if w == "INJECT3":
            terms[own2] = -coeff["own2"]
            terms[Q2] = -coeff["Q2"]
        m.eq(terms, coeff.get("intercept", 0))

        # The public valid deficit upper bounds are below every q lower bound.
        # Consequently clip(d,0,q) = max(d,0) throughout the public domain.
        L, U = problem["deficit_bounds"][w]
        if U >= min(dv["domains"].get(w, [dv["fixed"].get(w, 0)])):
            raise ValueError("Cannot certify that upper clipping is inactive")
        c = m.var("positive_deficit_" + w)
        b = m.var("positive_branch_" + w, 0, 1, True)
        m.ge({c: 1, d: -1}, 0)
        m.ge({c: 1}, 0)
        m.le({c: 1, b: -max(U, 0)}, 0)
        m.le({c: 1, d: -1, b: -L}, -L)
        r[w] = m.var("r_" + w)
        m.eq({r[w]: 1, q[w]: -1, c: 1})

    R = m.var("R")
    m.eq({R: 1, **{v: -1 for v in r.values()}})
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = pwl(m, "Z2", Z, features["Z2"])
    fopt = m.var("FOPT")
    fc = problem["layer2"]["FOPT"]["coefficients"]
    fterms = {fopt: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        fterms[r[w]] = -fc[f"r{i}"] / 20
    m.eq(fterms, fc["intercept"] - sum(fc[f"r{i}"] * 4 for i in range(1, 9)))
    fwit = m.var("FWIT")
    fw = problem["layer2"]["FWIT"]["coefficients"]
    m.eq({fwit: 1, Z: -fw["Z"]}, fw["intercept"])
    m.le({fwit: 1}, epsilon)

    regimes = {}
    if "experimental_extension" in problem:
        ext = problem["experimental_extension"]
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            lo, hi = dv["domains"][w]
            y = m.var("regime_" + w, 0, 1, True)
            regimes[w] = y
            m.le({q[w]: 1, y: -(hi - threshold)}, threshold)
            m.ge({q[w]: 1, y: -(threshold - lo)}, lo)
        m.le({v: 1 for v in regimes.values()}, ext["max_high_regimes"])
        m.le({q[w]: 1 for w in ext["wells"]}, ext["group_capacity"])
    return m, q, r, R, fopt, fwit, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    problem = json.loads(PROBLEM.read_text())
    m, q, r, R, fopt, fwit, regimes = build(problem, args.epsilon)
    result = m.solve(fopt)
    if result.x is None or result.status != 0:
        raise RuntimeError(f"MILP did not reach optimality: {result.message}")
    x = result.x
    output = {
        "status": "optimal", "epsilon_FWIT": args.epsilon,
        "requested": {w: float(x[v]) for w, v in q.items()},
        "realized": {w: float(x[v]) for w, v in r.items()},
        "R": float(x[R]), "FOPT": float(x[fopt]), "FWIT": float(x[fwit]),
        "solver_gap": float(result.mip_gap),
    }
    if regimes:
        output["regimes"] = {w: int(round(x[v])) for w, v in regimes.items()}
    args.output.write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
