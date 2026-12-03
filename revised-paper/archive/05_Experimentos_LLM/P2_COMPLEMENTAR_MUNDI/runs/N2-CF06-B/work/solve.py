#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 model."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
SPEC = ROOT / "shared" / "problema_p2_public.json"


class Expr:
    def __init__(self, terms=None, constant=0.0):
        self.terms = dict(terms or {})
        self.constant = float(constant)

    @staticmethod
    def cast(other):
        return other if isinstance(other, Expr) else Expr(constant=other)

    def __add__(self, other):
        other = self.cast(other)
        terms = self.terms.copy()
        for k, v in other.terms.items():
            terms[k] = terms.get(k, 0.0) + v
        return Expr(terms, self.constant + other.constant)

    __radd__ = __add__

    def __neg__(self):
        return Expr({k: -v for k, v in self.terms.items()}, -self.constant)

    def __sub__(self, other):
        return self + -self.cast(other)

    def __rsub__(self, other):
        return self.cast(other) - self

    def __mul__(self, scalar):
        return Expr({k: v * scalar for k, v in self.terms.items()}, self.constant * scalar)

    __rmul__ = __mul__

    def __truediv__(self, scalar):
        return self * (1.0 / scalar)


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integrality = [], [], [], []
        self.rows = []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integrality.append(int(binary))
        return Expr({i: 1.0})

    def add(self, lhs, relation, rhs):
        e = Expr.cast(lhs) - rhs
        if relation == "==":
            lo = hi = -e.constant
        elif relation == "<=":
            lo, hi = -np.inf, -e.constant
        elif relation == ">=":
            lo, hi = -e.constant, np.inf
        else:
            raise ValueError(relation)
        self.rows.append((e.terms, lo, hi))

    def pwl(self, name, argument, nodes, values):
        if len(nodes) != len(values) or len(nodes) < 2 or not all(
            a < b for a, b in zip(nodes, nodes[1:])
        ):
            raise ValueError("Invalid PWL nodes")
        lam = [self.var(f"{name}.lambda[{i}]", 0, 1) for i in range(len(nodes))]
        seg = [self.var(f"{name}.segment[{i}]", binary=True) for i in range(len(nodes)-1)]
        value = self.var(f"{name}.value")
        self.add(sum(lam), "==", 1)
        self.add(sum(seg), "==", 1)
        self.add(argument, "==", sum((x * a for x, a in zip(nodes, lam)), Expr()))
        self.add(value, "==", sum((y * a for y, a in zip(values, lam)), Expr()))
        for i, a in enumerate(lam):
            adjacent = seg[max(0, i-1):min(i+1, len(seg))]
            self.add(a, "<=", sum(adjacent, Expr()))
        return value

    def solve(self, objective):
        data, row, col = [], [], []
        for i, (terms, _, _) in enumerate(self.rows):
            for j, coefficient in terms.items():
                if coefficient:
                    row.append(i); col.append(j); data.append(coefficient)
        matrix = coo_matrix((data, (row, col)), shape=(len(self.rows), len(self.names))).tocsr()
        constraints = LinearConstraint(matrix, [r[1] for r in self.rows], [r[2] for r in self.rows])
        c = np.zeros(len(self.names))
        for j, coefficient in objective.terms.items():
            c[j] = -coefficient
        result = milp(c, integrality=np.array(self.integrality),
                      bounds=Bounds(self.lower, self.upper), constraints=constraints,
                      options={"mip_rel_gap": 1e-9})
        return result


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    q = {}
    for w in wells:
        if w in p["decision_variables"]["fixed"]:
            q[w] = Expr(constant=p["decision_variables"]["fixed"][w])
        else:
            lo, hi = p["decision_variables"]["domains"][w]
            q[w] = m.var(f"q.{w}", lo, hi)
    m.add(sum(q.values(), Expr()), "<=", p["decision_variables"]["capacity_requested"])
    extension = p.get("experimental_extension")
    regimes = {}
    if extension:
        for w in extension["wells"]:
            y = m.var(f"regime.{w}", binary=True)
            regimes[w] = y
            lo, hi = p["decision_variables"]["domains"][w]
            threshold = extension["regime_threshold"]
            m.add(q[w], ">=", lo + (threshold-lo)*y)
            m.add(q[w], "<=", threshold + (hi-threshold)*y)
        m.add(sum(regimes.values(), Expr()), "<=", extension["max_high_regimes"])
        m.add(sum((q[w] for w in extension["wells"]), Expr()), "<=", extension["group_capacity"])

    Q = (sum(q.values(), Expr()) - 600) / 20
    pwls = p["pwl_functions"]
    own3 = (q["INJECT3"] - 80) / 20
    own2 = m.pwl("own2_INJECT3", own3, **{k: pwls["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = m.pwl("Q2", Q, **{k: pwls["Q2"][k] for k in ("nodes", "values")})
    r = {}
    for w in wells:
        terms = p["layer1_deficit_models"][w]
        own = (q[w] - 80) / 20
        d = (terms.get("intercept", 0) + terms.get("own", 0)*own
             + terms.get("Q", 0)*Q)
        if w == "INJECT3":
            d = d + terms["own2"]*own2 + terms["Q2"]*Q2
        if not terms:
            r[w] = q[w]
            continue
        # Bounds here are Big-M coefficients only; d and r have no imposed bounds.
        L, U = p["deficit_bounds"][w]
        t = m.var(f"positive_deficit.{w}", lo=0)
        positive = m.var(f"positive_branch.{w}", binary=True)
        m.add(t, ">=", d)
        m.add(t, "<=", d - L*(1-positive))
        m.add(t, "<=", U*positive)
        c = m.var(f"clipped_deficit.{w}", lo=0)
        below_q = m.var(f"below_requested.{w}", binary=True)
        m.add(c, "<=", t)
        m.add(c, "<=", q[w])
        m.add(c, ">=", t - U*(1-below_q))
        q_hi = p["decision_variables"]["fixed"].get(w)
        if q_hi is None:
            q_hi = p["decision_variables"]["domains"][w][1]
        m.add(c, ">=", q[w] - q_hi*below_q)
        r[w] = m.var(f"r.{w}")
        m.add(r[w], "==", q[w] - c)

    R = sum(r.values(), Expr())
    Z = (R - 600) / 20
    Z2 = m.pwl("Z2", Z, **{k: pwls["Z2"][k] for k in ("nodes", "values")})
    fc = p["layer2"]["FOPT"]["coefficients"]
    fopt = fc["intercept"] + sum((fc[f"r{i}"]*(r[w]-80)/20
                                  for i, w in enumerate(wells, 1)), Expr()) + fc["Z2"]*Z2
    fw = p["layer2"]["FWIT"]["coefficients"]
    fwit = fw["intercept"] + fw["Z"]*Z
    m.add(fwit, "<=", epsilon)
    return m, q, r, R, fopt, fwit, regimes


def evaluate(e, x):
    return e.constant + sum(v*x[i] for i, v in e.terms.items())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(SPEC.read_text())
    m, q, r, R, fopt, fwit, regimes = build(p, args.epsilon)
    result = m.solve(fopt)
    if result.x is None:
        output = {"status": "infeasible" if result.status == 2 else "error",
                  "epsilon_FWIT": args.epsilon, "solver_message": result.message}
    else:
        x = result.x
        output = {
            "status": "optimal" if result.status == 0 else "limit",
            "epsilon_FWIT": args.epsilon,
            "requested": {w: evaluate(e, x) for w, e in q.items()},
            "realized": {w: evaluate(e, x) for w, e in r.items()},
            "R": evaluate(R, x),
            "FOPT": evaluate(fopt, x),
            "FWIT": evaluate(fwit, x),
            "solver_gap": float(result.mip_gap),
            "regimes": {w: int(round(evaluate(e, x))) for w, e in regimes.items()},
        }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2) + "\n")
    if result.x is None:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
