#!/usr/bin/env python3
"""Solve the public P2 v3 problem with an exact graph MILP (SciPy/HiGHS)."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer, self.cost = [], [], [], [], []
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lower=-math.inf, upper=math.inf, binary=False, cost=0.0):
        index = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lower)
        self.upper.append(1.0 if binary else upper)
        self.integer.append(1 if binary else 0)
        self.cost.append(cost)
        return index

    def row(self, terms, lower=-math.inf, upper=math.inf):
        self.rows.append({k: v for k, v in terms.items() if v != 0})
        self.row_lower.append(lower)
        self.row_upper.append(upper)

    def eq(self, terms, value):
        self.row(terms, value, value)

    def pwl(self, name, argument, nodes, values):
        """Union of closed adjacent line segments; no extrapolation."""
        assert len(nodes) == len(values) and len(nodes) >= 2
        assert all(a < b for a, b in zip(nodes, nodes[1:]))
        y = self.var(name)
        segments = [self.var(f"{name}.segment[{j}]", binary=True)
                    for j in range(len(nodes) - 1)]
        fractions = [self.var(f"{name}.fraction[{j}]", lower=0)
                     for j in range(len(segments))]
        self.eq({s: 1 for s in segments}, 1)
        for t, s in zip(fractions, segments):
            self.row({t: 1, s: -1}, upper=0)
        x_row, y_row = {argument: 1}, {y: 1}
        for j, (s, t) in enumerate(zip(segments, fractions)):
            x_row[s] = -nodes[j]
            x_row[t] = -(nodes[j + 1] - nodes[j])
            y_row[s] = -values[j]
            y_row[t] = -(values[j + 1] - values[j])
        self.eq(x_row, 0)
        self.eq(y_row, 0)
        return y

    def solve(self):
        row_indices, col_indices, data = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                row_indices.append(i)
                col_indices.append(j)
                data.append(value)
        matrix = coo_matrix((data, (row_indices, col_indices)),
                            shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.array(self.cost), integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix, self.row_lower, self.row_upper),
                    options={"mip_rel_gap": 1e-9})


def make_model(problem, epsilon):
    m = Model()
    wells = problem["wells"]
    domains = problem["decision_variables"]["domains"]
    fixed = problem["decision_variables"]["fixed"]
    q = {w: m.var(f"q.{w}", *(domains[w] if w in domains else (fixed[w], fixed[w])))
         for w in wells}
    m.row({v: 1 for v in q.values()}, upper=problem["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own = {w: m.var(f"own.{w}") for w in wells}
    for w in wells:
        m.eq({own[w]: 20, q[w]: -1}, -80)
    pw = problem["pwl_functions"]
    own2 = m.pwl("own2.INJECT3", own["INJECT3"], **select_pwl(pw["own2_INJECT3"]))
    Q2 = m.pwl("Q2", Q, **select_pwl(pw["Q2"]))

    d, r = {}, {}
    for w in wells:
        coefficients = problem["layer1_deficit_models"][w]
        d[w] = m.var(f"deficit.{w}")
        terms = {d[w]: 1}
        for key, variable in (("own", own[w]), ("Q", Q),
                              ("own2", own2), ("Q2", Q2)):
            if key in coefficients:
                terms[variable] = terms.get(variable, 0) - coefficients[key]
        m.eq(terms, coefficients.get("intercept", 0))
        r[w] = m.var(f"r.{w}")
        if not coefficients:
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        # Certified interval bounds are used ONLY for these Big-M coefficients.
        low, high = problem["deficit_bounds"][w]
        if not (low <= 0 <= high):
            raise ValueError(f"invalid public deficit bounds: {w}")
        clip = m.var(f"clip.{w}", lower=0)
        positive = m.var(f"positive.{w}", binary=True)
        m.row({clip: 1, d[w]: -1}, lower=0)
        m.row({clip: 1, d[w]: -1, positive: -low}, upper=-low)
        m.row({clip: 1, positive: -high}, upper=0)
        m.eq({r[w]: 1, q[w]: -1, clip: 1}, 0)
        # The public upper bound for deficit is below the domain minimum for q.
        # Consequently max(deficit,0) == clip(deficit,0,q) everywhere feasible.
        q_min = domains[w][0] if w in domains else fixed[w]
        if high >= q_min:
            raise ValueError(f"clip simplification is not certified: {w}")

    Z = m.var("Z")
    m.eq({Z: 20, **{v: -1 for v in r.values()}}, -600)
    Z2 = m.pwl("Z2", Z, **select_pwl(pw["Z2"]))
    fopt = m.var("FOPT", cost=-1)
    fcoef = problem["layer2"]["FOPT"]["coefficients"]
    fterms = {fopt: 1, Z2: -fcoef["Z2"]}
    for i, w in enumerate(wells, 1):
        fterms[r[w]] = -fcoef[f"r{i}"] / 20
    m.eq(fterms, fcoef["intercept"] - sum(fcoef[f"r{i}"] * 80 / 20 for i in range(1, 9)))
    fwit = m.var("FWIT")
    wcoef = problem["layer2"]["FWIT"]["coefficients"]
    m.eq({fwit: 1, Z: -wcoef["Z"]}, wcoef["intercept"])
    m.row({fwit: 1}, upper=epsilon)

    extension = problem.get("experimental_extension")
    regimes = {}
    if extension:
        threshold = extension["regime_threshold"]
        for w in extension["wells"]:
            low, high = domains[w]
            y = regimes[w] = m.var(f"regime.{w}", binary=True)
            m.row({q[w]: 1, y: -(high - threshold)}, upper=threshold)
            m.row({q[w]: 1, y: -(threshold - low)}, lower=low)
        m.row({regimes[w]: 1 for w in regimes}, upper=extension["max_high_regimes"])
        m.row({q[w]: 1 for w in regimes}, upper=extension["group_capacity"])
    return m, {"q": q, "r": r, "fopt": fopt, "fwit": fwit, "regimes": regimes}


def select_pwl(item):
    return {"nodes": item["nodes"], "values": item["values"]}


def run(epsilon):
    problem = json.loads(PUBLIC.read_text())
    m, indices = make_model(problem, epsilon)
    result = m.solve()
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(result.status, "error")
    output = {"status": status, "epsilon_FWIT": epsilon, "requested": None,
              "realized": None, "R": None, "FOPT": None, "FWIT": None,
              "solver_gap": None}
    if indices["regimes"]:
        output["regimes"] = None
    if result.x is not None:
        x = result.x
        output["requested"] = {w: float(x[j]) for w, j in indices["q"].items()}
        output["realized"] = {w: float(x[j]) for w, j in indices["r"].items()}
        output["R"] = sum(output["realized"].values())
        output["FOPT"] = float(x[indices["fopt"]])
        output["FWIT"] = float(x[indices["fwit"]])
        output["solver_gap"] = float(result.mip_gap) if result.mip_gap is not None else None
        if indices["regimes"]:
            output["regimes"] = {w: int(round(x[j])) for w, j in indices["regimes"].items()}
    if status != "optimal":
        output["message"] = str(result.message)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    try:
        if not math.isfinite(args.epsilon):
            raise ValueError("epsilon must be finite")
        output = run(args.epsilon)
    except Exception as exc:
        output = {"status": "error", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "regimes": None, "message": f"{type(exc).__name__}: {exc}"}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    return 0 if output["status"] == "optimal" else 1


if __name__ == "__main__":
    sys.exit(main())
