#!/usr/bin/env python3
"""Exact MILP for the public P2 instance. Requires scipy (HiGHS backend)."""

import argparse
import json
import math
import warnings
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "shared/problema_p2_public.json").read_text())
WELLS = DATA["wells"]


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.row_lower, self.row_upper, self.labels = [], [], [], []

    def var(self, name, lower=-math.inf, upper=math.inf, integer=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(lower)
        self.upper.append(upper)
        self.integer.append(int(integer))
        return i

    def row(self, label, terms, lower=-math.inf, upper=math.inf):
        self.labels.append(label)
        self.rows.append({i: v for i, v in terms.items() if v != 0})
        self.row_lower.append(lower)
        self.row_upper.append(upper)

    def eq(self, label, terms, value):
        self.row(label, terms, value, value)

    def le(self, label, terms, value):
        self.row(label, terms, upper=value)

    def ge(self, label, terms, value):
        self.row(label, terms, lower=value)

    def pwl(self, name, argument, specification):
        nodes, values = specification["nodes"], specification["values"]
        assert len(nodes) == len(values) and len(nodes) > 1
        assert all(a < b for a, b in zip(nodes, nodes[1:]))
        lam = [self.var(f"{name}.lambda[{j}]", 0, 1) for j in range(len(nodes))]
        seg = [self.var(f"{name}.segment[{j}]", 0, 1, True)
               for j in range(len(nodes) - 1)]
        value = self.var(f"{name}.value")
        self.eq(f"{name}.lambda_sum", {i: 1 for i in lam}, 1)
        self.eq(f"{name}.segment_sum", {i: 1 for i in seg}, 1)
        for j, x in enumerate(lam):
            terms = {x: 1}
            if j > 0:
                terms[seg[j - 1]] = -1
            if j < len(seg):
                terms[seg[j]] = -1
            self.le(f"{name}.adjacency[{j}]", terms, 0)
        self.eq(f"{name}.argument", {argument: 1, **{i: -v for i, v in zip(lam, nodes)}}, 0)
        self.eq(f"{name}.interpolation", {value: 1, **{i: -v for i, v in zip(lam, values)}}, 0)
        return value

    def matrices(self):
        rr, cc, vv = [], [], []
        for j, row in enumerate(self.rows):
            for i, v in row.items():
                rr.append(j); cc.append(i); vv.append(v)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return Bounds(self.lower, self.upper), LinearConstraint(matrix, self.row_lower, self.row_upper)

    def manifest(self, objective):
        def number(x):
            return None if not math.isfinite(x) else x
        constraints = []
        for j, label in enumerate(self.labels):
            upper = "$epsilon_FWIT" if label == "epsilon_FWIT" else number(self.row_upper[j])
            constraints.append({"name": label, "lower": number(self.row_lower[j]),
                                "upper": upper,
                                "terms": {self.names[i]: v for i, v in self.rows[j].items()}})
        return {
            "schema": "p2-exact-milp-v1",
            "source": "shared/problema_p2_public.json",
            "epsilon_FWIT": "parameter in FWIT row upper bound",
            "objective": {"sense": "minimize negative variable FOPT", "terms": {self.names[i]: v for i, v in enumerate(objective) if v}},
            "variables": [{"name": n, "lower": number(self.lower[i]), "upper": number(self.upper[i]), "integer": bool(self.integer[i])} for i, n in enumerate(self.names)],
            "constraints": constraints,
        }


def build(epsilon):
    m = Model()
    q, r, deficit, clip, active = {}, {}, {}, {}, {}
    fixed = DATA["decision_variables"]["fixed"]
    domains = DATA["decision_variables"]["domains"]
    for w in WELLS:
        lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
        q[w] = m.var(f"q.{w}", lo, hi)
        r[w] = m.var(f"r.{w}")
    m.le("capacity_requested", {q[w]: 1 for w in WELLS}, DATA["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    m.eq("Q_definition", {Q: 20, **{q[w]: -1 for w in WELLS}}, -600)
    own3 = m.var("own_INJECT3")
    m.eq("own_INJECT3_definition", {own3: 20, q["INJECT3"]: -1}, -80)
    own3_2 = m.pwl("own2_INJECT3", own3, DATA["pwl_functions"]["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, DATA["pwl_functions"]["Q2"])

    for w in WELLS:
        coeff = DATA["layer1_deficit_models"][w]
        if not coeff:
            m.eq(f"realized_identity.{w}", {r[w]: 1, q[w]: -1}, 0)
            continue
        d = deficit[w] = m.var(f"deficit.{w}")
        terms = {d: 1}
        intercept = coeff.get("intercept", 0)
        if "own" in coeff:
            terms[q[w]] = terms.get(q[w], 0) - coeff["own"] / 20
            intercept -= coeff["own"] * 4
        if "Q" in coeff:
            terms[Q] = -coeff["Q"]
        if "own2" in coeff:
            terms[own3_2] = -coeff["own2"]
        if "Q2" in coeff:
            terms[Q2] = -coeff["Q2"]
        m.eq(f"deficit_definition.{w}", terms, intercept)

        # Public conservative bounds imply d < q throughout the original domain.
        # Thus clip(d,0,q) = max(0,d), even after regime restrictions.
        L, U = DATA["deficit_bounds"][w]
        assert U < ((fixed[w] if w in fixed else domains[w][0]))
        L -= 1e-7; U += 1e-7  # outward padding of reported decimal bounds
        c = clip[w] = m.var(f"clip.{w}", 0)
        b = active[w] = m.var(f"clip_active.{w}", 0, 1, True)
        m.ge(f"clip_ge_deficit.{w}", {c: 1, d: -1}, 0)
        m.le(f"clip_when_inactive.{w}", {c: 1, b: -U}, 0)
        m.le(f"clip_when_active.{w}", {c: 1, d: -1, b: -L}, -L)
        m.eq(f"realized_definition.{w}", {r[w]: 1, q[w]: -1, c: 1}, 0)

    Z = m.var("Z")
    m.eq("Z_definition", {Z: 20, **{r[w]: -1 for w in WELLS}}, -600)
    Z2 = m.pwl("Z2", Z, DATA["pwl_functions"]["Z2"])
    fopt = m.var("FOPT")
    fc = DATA["layer2"]["FOPT"]["coefficients"]
    f_terms = {fopt: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(WELLS, 1):
        f_terms[r[w]] = -fc[f"r{i}"] / 20
    m.eq("FOPT_definition", f_terms, fc["intercept"] - 4 * sum(fc[f"r{i}"] for i in range(1, 9)))
    fwit = m.var("FWIT")
    wc = DATA["layer2"]["FWIT"]["coefficients"]
    m.eq("FWIT_definition", {fwit: 1, Z: -wc["Z"]}, wc["intercept"])
    m.le("epsilon_FWIT", {fwit: 1}, epsilon)

    exp = DATA["experimental_extension"]
    regimes = {}
    for w in exp["wells"]:
        y = regimes[w] = m.var(f"regime.{w}", 0, 1, True)
        lo, hi = domains[w]
        threshold = exp["regime_threshold"]
        m.le(f"regime_upper.{w}", {q[w]: 1, y: -(hi - threshold)}, threshold)
        m.ge(f"regime_lower.{w}", {q[w]: 1, y: -(threshold - lo)}, lo)
    m.le("experimental_group_capacity", {q[w]: 1 for w in exp["wells"]}, exp["group_capacity"])
    m.le("experimental_max_high_regimes", {y: 1 for y in regimes.values()}, exp["max_high_regimes"])
    objective = np.zeros(len(m.names))
    objective[fopt] = -1
    return m, objective, q, r, regimes, fopt, fwit


def solve(epsilon):
    m, objective, q, r, regimes, fopt, fwit = build(epsilon)
    bounds, constraints = m.matrices()
    # SciPy forwards this HiGHS option despite not listing it in its own wrapper.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Unrecognized options detected")
        result = milp(objective, integrality=m.integer, bounds=bounds, constraints=constraints,
                      options={"mip_rel_gap": 1e-9, "mip_feasibility_tolerance": 1e-9})
    statuses = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}
    output = {"status": statuses.get(result.status, "error"), "epsilon_FWIT": epsilon,
              "requested": None, "realized": None, "R": None, "FOPT": None,
              "FWIT": None, "solver_gap": None, "regimes": None}
    if result.x is not None:
        x = result.x
        output.update(requested={w: float(x[q[w]]) for w in WELLS},
                      realized={w: float(x[r[w]]) for w in WELLS},
                      R=float(sum(x[r[w]] for w in WELLS)),
                      FOPT=float(x[fopt]), FWIT=float(x[fwit]),
                      solver_gap=float(result.mip_gap) if result.mip_gap is not None else None,
                      regimes={w: int(round(x[y])) for w, y in regimes.items()})
    output["solver_message"] = result.message
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("--epsilon must be finite")
    outcome = solve(args.epsilon)
    args.output.write_text(json.dumps(outcome, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
