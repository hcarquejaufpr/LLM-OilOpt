#!/usr/bin/env python3
"""Exact disjunctive MILP for the public P2 specification."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class Expr:
    def __init__(self, terms=None, constant=0.0):
        self.terms = terms or {}
        self.constant = float(constant)

    def __add__(self, other):
        other = other if isinstance(other, Expr) else Expr(constant=other)
        result = self.terms.copy()
        for i, v in other.terms.items():
            result[i] = result.get(i, 0.0) + v
        return Expr(result, self.constant + other.constant)

    __radd__ = __add__

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + -other if isinstance(other, Expr) else self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, scalar):
        return Expr({i: scalar * v for i, v in self.terms.items()}, scalar * self.constant)

    __rmul__ = __mul__

    def value(self, x):
        return self.constant + sum(v * x[i] for i, v in self.terms.items())


class Model:
    def __init__(self):
        self.lower, self.upper, self.integer = [], [], []
        self.rows, self.lowers, self.uppers = [], [], []

    def var(self, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.lower)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integer.append(int(binary))
        return Expr({i: 1.0})

    def add(self, expression, lo=-np.inf, hi=np.inf):
        self.rows.append(expression.terms)
        self.lowers.append(lo - expression.constant)
        self.uppers.append(hi - expression.constant)

    def eq(self, expression):
        self.add(expression, 0.0, 0.0)

    def le(self, expression):
        self.add(expression, hi=0.0)

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for row, terms in enumerate(self.rows):
            for col, value in terms.items():
                if value:
                    rr.append(row)
                    cc.append(col)
                    vv.append(value)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.lower))).tocsr()
        costs = np.zeros(len(self.lower))
        for i, value in objective.terms.items():
            costs[i] = -value
        return milp(costs, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix, self.lowers, self.uppers),
                    options={"mip_rel_gap": 1e-9})


def interpolate_graph(m, x, table):
    """One selected segment and its local interpolation coordinate."""
    nodes, values = table["nodes"], table["values"]
    b = [m.var(binary=True) for _ in range(len(nodes) - 1)]
    t = [m.var(lo=0.0, hi=1.0) for _ in b]
    m.eq(sum(b) - 1)
    for tj, bj in zip(t, b):
        m.le(tj - bj)
    m.eq(x - sum((nodes[j] * b[j] + (nodes[j + 1] - nodes[j]) * t[j])
                   for j in range(len(b))))
    y = m.var()
    m.eq(y - sum((values[j] * b[j] + (values[j + 1] - values[j]) * t[j])
                   for j in range(len(b))))
    return y


def build_and_solve(p, epsilon):
    m = Model()
    wells = p["wells"]
    dv = p["decision_variables"]
    q = {w: m.var(lo=v, hi=v) for w, v in dv["fixed"].items()}
    q.update({w: m.var(lo=dom[0], hi=dom[1]) for w, dom in dv["domains"].items()})
    m.add(sum(q.values()), hi=dv["capacity_requested"])
    Q = (sum(q.values()) - 600) * 0.05
    tables = p["pwl_functions"]
    q2 = interpolate_graph(m, Q, tables["Q2"])
    own3 = (q["INJECT3"] - 80) * 0.05
    own2 = interpolate_graph(m, own3, tables["own2_INJECT3"])

    r = {}
    for w in wells:
        data = p["layer1_deficit_models"][w]
        own = (q[w] - 80) * 0.05
        deficit = (data.get("intercept", 0) + data.get("own", 0) * own
                   + data.get("Q", 0) * Q)
        if w == "INJECT3":
            deficit = deficit + data["own2"] * own2 + data["Q2"] * q2
        if data:
            # Bounds are used as coefficients only. The deficit itself is unbounded.
            low, high = p["deficit_bounds"][w]
            low -= 1e-6
            high += 1e-6
            positive = m.var(lo=0)
            active = m.var(binary=True)
            m.add(positive - deficit, lo=0)
            m.le(positive - deficit + low * (1 - active))
            m.le(positive - high * active)
            # high < min(q_w), so clip(deficit, 0, q_w) = max(deficit, 0).
            realized = m.var()
            m.eq(realized - q[w] + positive)
        else:
            realized = q[w]
        r[w] = realized

    extension = p.get("experimental_extension")
    regimes = {}
    if extension:
        threshold = extension["regime_threshold"]
        for w in extension["wells"]:
            y = m.var(binary=True)
            regimes[w] = y
            lo, hi = dv["domains"][w]
            m.le(q[w] - threshold - (hi - threshold) * y)
            m.le(threshold - q[w] - (threshold - lo) * (1 - y))
        m.add(sum(regimes.values()), hi=extension["max_high_regimes"])
        m.add(sum(q[w] for w in extension["wells"]), hi=extension["group_capacity"])

    R = sum(r.values())
    Z = (R - 600) * 0.05
    z2 = interpolate_graph(m, Z, tables["Z2"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    fopt = (fc["intercept"] +
            sum(fc[f"r{i}"] * (r[w] - 80) * 0.05 for i, w in enumerate(wells, 1)) +
            fc["Z2"] * z2)
    fw = p["layer2"]["FWIT"]["coefficients"]
    fwit = fw["intercept"] + fw["Z"] * Z
    m.add(fwit, hi=epsilon)
    result = m.solve(fopt)
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded"}.get(result.status, "error")
    output = dict(status=status, epsilon_FWIT=epsilon, requested=None, realized=None,
                  R=None, FOPT=None, FWIT=None, solver_gap=None)
    if result.x is not None:
        x = result.x
        gap = getattr(result, "mip_gap", None)
        output.update(requested={w: q[w].value(x) for w in wells},
                      realized={w: r[w].value(x) for w in wells},
                      R=R.value(x), FOPT=fopt.value(x), FWIT=fwit.value(x),
                      solver_gap=float(gap) if gap is not None and math.isfinite(gap) else None)
        if extension:
            output["regimes"] = {w: int(round(y.value(x))) for w, y in regimes.items()}
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    result = build_and_solve(p, args.epsilon)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
