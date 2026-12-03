#!/usr/bin/env python3
"""Exact MILP for the public P2 model. Requires SciPy/HiGHS."""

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
        self.names, self.lb, self.ub, self.integrality, self.cost = [], [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False, cost=0.0):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lo)
        self.ub.append(1.0 if binary else hi)
        self.integrality.append(int(binary))
        self.cost.append(cost)
        return i

    def row(self, coefficients, lo=-math.inf, hi=math.inf):
        self.rows.append(coefficients)
        self.row_lb.append(lo)
        self.row_ub.append(hi)

    def eq(self, coefficients, rhs):
        self.row(coefficients, rhs, rhs)

    def pwl(self, name, x, table):
        """Select exactly one closed segment and interpolate on it."""
        xs, ys = table["nodes"], table["values"]
        y = self.var(name)
        select, fraction = [], []
        for j in range(len(xs) - 1):
            a = self.var(f"{name}.segment[{j}]", binary=True)
            t = self.var(f"{name}.fraction[{j}]", lo=0, hi=1)
            select.append(a)
            fraction.append(t)
            self.row({t: 1, a: -1}, hi=0)
        self.eq({a: 1 for a in select}, 1)
        x_row, y_row = {x: 1}, {y: 1}
        for j, (a, t) in enumerate(zip(select, fraction)):
            x_row[a] = -xs[j]
            x_row[t] = -(xs[j + 1] - xs[j])
            y_row[a] = -ys[j]
            y_row[t] = -(ys[j + 1] - ys[j])
        self.eq(x_row, 0)
        self.eq(y_row, 0)
        return y

    def solve(self):
        ii, jj, vv = [], [], []
        for k, row in enumerate(self.rows):
            for j, value in row.items():
                if value:
                    ii.append(k)
                    jj.append(j)
                    vv.append(value)
        mat = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(
            np.asarray(self.cost), integrality=np.asarray(self.integrality),
            bounds=Bounds(self.lb, self.ub),
            constraints=LinearConstraint(mat, self.row_lb, self.row_ub),
            options={"mip_rel_gap": 1e-9},
        )


def interpolate(x, table):
    xs, ys = table["nodes"], table["values"]
    if x < xs[0] - 1e-7 or x > xs[-1] + 1e-7:
        raise ValueError("PWL argument outside public nodes")
    x = min(max(x, xs[0]), xs[-1])
    for j in range(len(xs) - 1):
        if x <= xs[j + 1]:
            return ys[j] + (ys[j + 1] - ys[j]) * (x - xs[j]) / (xs[j + 1] - xs[j])
    return ys[-1]


def build(public, epsilon):
    model = Model()
    wells = public["wells"]
    domains = public["decision_variables"]["domains"]
    fixed = public["decision_variables"]["fixed"]
    q = {}
    for w in wells:
        lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
        q[w] = model.var("q." + w, lo, hi)
    model.row({q[w]: 1 for w in wells}, hi=public["decision_variables"]["capacity_requested"])
    regimes = {}
    if "experimental_extension" in public:
        extension = public["experimental_extension"]
        threshold = extension["regime_threshold"]
        for w in extension["wells"]:
            lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
            y = model.var("regime." + w, binary=True)
            regimes[w] = y
            # y=0: q<=threshold; y=1: q>=threshold.
            model.row({q[w]: 1, y: -(hi - threshold)}, hi=threshold)
            model.row({q[w]: 1, y: -(threshold - lo)}, lo=lo)
        model.row({y: 1 for y in regimes.values()}, hi=extension["max_high_regimes"])
        model.row({q[w]: 1 for w in extension["wells"]}, hi=extension["group_capacity"])

    Q = model.var("Q")
    model.eq({Q: 1, **{q[w]: -1 / 20 for w in wells}}, -30)
    own3 = model.var("own.INJECT3")
    model.eq({own3: 1, q["INJECT3"]: -1 / 20}, -4)
    tables = public["pwl_functions"]
    own2 = model.pwl("PWL.own2_INJECT3", own3, tables["own2_INJECT3"])
    Q2 = model.pwl("PWL.Q2", Q, tables["Q2"])

    r = {}
    for w in wells:
        formula = public["layer1_deficit_models"][w]
        r[w] = model.var("r." + w)
        if not formula:
            model.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d = model.var("deficit." + w)
        row = {d: 1, q[w]: -formula.get("own", 0) / 20,
               Q: -formula.get("Q", 0)}
        if w == "INJECT3":
            row[own2] = -formula["own2"]
            row[Q2] = -formula["Q2"]
        model.eq(row, formula.get("intercept", 0) - 4 * formula.get("own", 0))
        lower, upper = public["deficit_bounds"][w]
        q_lower = fixed[w] if w in fixed else domains[w][0]
        if upper >= q_lower:
            raise ValueError("Public deficit bound does not exclude upper clipping")
        # The supplied bounds only size the disjunction; they are not d bounds.
        mneg = max(0, -lower) + 1e-8
        mpos = max(0, upper) + 1e-8
        s = model.var("clipped_deficit." + w, lo=0)
        positive = model.var("positive_deficit." + w, binary=True)
        model.row({s: 1, d: -1}, lo=0)
        model.row({s: 1, positive: -mpos}, hi=0)
        model.row({s: 1, d: -1, positive: mneg}, hi=mneg)
        model.eq({r[w]: 1, q[w]: -1, s: 1}, 0)

    Z = model.var("Z")
    model.eq({Z: 1, **{r[w]: -1 / 20 for w in wells}}, -30)
    Z2 = model.pwl("PWL.Z2", Z, tables["Z2"])
    fw = public["layer2"]["FWIT"]["coefficients"]
    model.row({Z: fw["Z"]}, hi=epsilon - fw["intercept"])
    fc = public["layer2"]["FOPT"]["coefficients"]
    for i, w in enumerate(wells, 1):
        model.cost[r[w]] = -fc[f"r{i}"] / 20
    model.cost[Z2] = -fc["Z2"]
    return model, q, r, regimes


def evaluate(public, q, r):
    wells = public["wells"]
    R = sum(r.values())
    Z = (R - 600) / 20
    fc = public["layer2"]["FOPT"]["coefficients"]
    fopt = fc["intercept"] + sum(
        fc[f"r{i}"] * (r[w] - 80) / 20 for i, w in enumerate(wells, 1)
    ) + fc["Z2"] * interpolate(Z, public["pwl_functions"]["Z2"])
    fw = public["layer2"]["FWIT"]["coefficients"]
    return R, fopt, fw["intercept"] + fw["Z"] * Z


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    public = json.loads(PUBLIC.read_text())
    model, q_idx, r_idx, regime_idx = build(public, args.epsilon)
    result = model.solve()
    if result.x is None:
        output = {"status": "infeasible" if result.status == 2 else "error",
                  "epsilon_FWIT": args.epsilon, "requested": None, "realized": None,
                  "R": None, "FOPT": None, "FWIT": None, "solver_gap": None,
                  "solver_message": result.message}
        if regime_idx:
            output["regimes"] = None
    else:
        q = {w: float(result.x[j]) for w, j in q_idx.items()}
        r = {w: float(result.x[j]) for w, j in r_idx.items()}
        R, fopt, fwit = evaluate(public, q, r)
        output = {"status": "optimal" if result.status == 0 else "feasible",
                  "epsilon_FWIT": args.epsilon, "requested": q, "realized": r,
                  "R": R, "FOPT": fopt, "FWIT": fwit,
                  "solver_gap": float(result.mip_gap)}
        if regime_idx:
            output["regimes"] = {w: int(round(result.x[j])) for w, j in regime_idx.items()}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
