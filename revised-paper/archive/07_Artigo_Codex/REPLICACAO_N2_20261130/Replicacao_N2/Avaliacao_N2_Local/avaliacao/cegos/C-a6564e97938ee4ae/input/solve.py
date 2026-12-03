#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 instance (SciPy/HiGHS only)."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "shared" / "problema_p2_public.json"


class Builder:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality, self.rows = [], [], [], [], []

    def var(self, name, lb=-np.inf, ub=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lb)
        self.ub.append(1.0 if binary else ub)
        self.integrality.append(int(binary))
        return k

    def row(self, terms, lb=-np.inf, ub=np.inf):
        self.rows.append((dict(terms), float(lb), float(ub)))

    def eq(self, terms, value=0):
        self.row(terms, value, value)

    def le(self, terms, value=0):
        self.row(terms, ub=value)

    def ge(self, terms, value=0):
        self.row(terms, lb=value)

    def pwl(self, name, x, nodes, values):
        """One selected segment, two convex weights; exact graph, no extrapolation."""
        assert len(nodes) == len(values) and len(nodes) >= 2
        assert all(a < b for a, b in zip(nodes, nodes[1:]))
        out = self.var(name)
        seg = [self.var(f"{name}.segment.{j}", binary=True)
               for j in range(len(nodes) - 1)]
        left = [self.var(f"{name}.left.{j}", lb=0)
                for j in range(len(seg))]
        right = [self.var(f"{name}.right.{j}", lb=0)
                 for j in range(len(seg))]
        self.eq({k: 1 for k in seg}, 1)
        for s, l, r in zip(seg, left, right):
            self.eq({l: 1, r: 1, s: -1})
        xrow, yrow = {x: 1}, {out: 1}
        for j, (l, r) in enumerate(zip(left, right)):
            xrow[l] = -nodes[j]
            xrow[r] = -nodes[j + 1]
            yrow[l] = -values[j]
            yrow[r] = -values[j + 1]
        self.eq(xrow)
        self.eq(yrow)
        return out

    def matrix(self):
        ri, ci, data, lo, hi = [], [], [], [], []
        for j, (terms, a, b) in enumerate(self.rows):
            for k, v in terms.items():
                if v:
                    ri.append(j)
                    ci.append(k)
                    data.append(v)
            lo.append(a)
            hi.append(b)
        a = coo_matrix((data, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        return LinearConstraint(a, lo, hi)


def build(problem, epsilon):
    b = Builder()
    wells = problem["wells"]
    domains = problem["decision_variables"]["domains"]
    fixed = problem["decision_variables"]["fixed"]
    q = {w: b.var("q." + w, *(domains[w] if w in domains else (fixed[w], fixed[w])))
         for w in wells}
    r = {w: b.var("r." + w) for w in wells}
    d = {w: b.var("deficit." + w) for w in wells}
    c = {w: b.var("clip." + w, lb=0) for w in wells}
    Q = b.var("Q")
    Z = b.var("Z")
    b.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    b.eq({Z: 20, **{r[w]: -1 for w in wells}}, -600)
    b.le({q[w]: 1 for w in wells}, problem["decision_variables"]["capacity_requested"])

    pwl = problem["pwl_functions"]
    own3 = b.var("own.INJECT3")
    b.eq({own3: 20, q["INJECT3"]: -1}, -80)
    own2 = b.pwl("PWL.own2_INJECT3", own3, **{
        "nodes": pwl["own2_INJECT3"]["nodes"],
        "values": pwl["own2_INJECT3"]["values"]})
    Q2 = b.pwl("PWL.Q2", Q, pwl["Q2"]["nodes"], pwl["Q2"]["values"])
    Z2 = b.pwl("PWL.Z2", Z, pwl["Z2"]["nodes"], pwl["Z2"]["values"])

    for w in wells:
        model = problem["layer1_deficit_models"][w]
        terms = {d[w]: 1}
        if "Q" in model:
            terms[Q] = -model["Q"]
        if "Q2" in model:
            terms[Q2] = -model["Q2"]
        if "own" in model:
            terms[q[w]] = -model["own"] / 20
        if "own2" in model:
            terms[own2] = -model["own2"]
        b.eq(terms, model.get("intercept", 0) - model.get("own", 0) * 4)

        # Auxiliary published interval bounds supply Big-M values only. A small
        # outward pad absorbs decimal rounding; d and r receive no bounds here.
        lower, upper = problem["deficit_bounds"][w]
        lower -= 1e-6
        upper += 1e-6
        U = max(0, upper)
        L = min(0, lower)
        positive = b.var("positive." + w, binary=True)
        u = b.var("positive_part." + w, lb=0)
        # u = max(d, 0)
        b.ge({u: 1, d[w]: -1})
        b.le({u: 1, d[w]: -1, positive: -L}, -L)
        b.le({u: 1, positive: -U})
        # c = min(u, q), with both equality branches represented.
        low_q, high_q = domains.get(w, (fixed.get(w), fixed.get(w)))
        smaller = b.var("clip_first." + w, binary=True)
        b.le({c[w]: 1, u: -1})
        b.le({c[w]: 1, q[w]: -1})
        b.ge({c[w]: 1, u: -1, smaller: -(max(0, U - low_q))},
             -max(0, U - low_q))
        b.ge({c[w]: 1, q[w]: -1, smaller: high_q})
        b.eq({r[w]: 1, q[w]: -1, c[w]: 1})

    ext = problem.get("experimental_extension")
    regimes = {}
    if ext:
        t = ext["regime_threshold"]
        for w in ext["wells"]:
            low, high = domains[w]
            y = b.var("regime." + w, binary=True)
            regimes[w] = y
            # y=0 => q<=t; y=1 => q>=t. Equality permits either.
            b.le({q[w]: 1, y: -(high - t)}, t)
            b.ge({q[w]: 1, y: -(t - low)}, low)
        b.le({regimes[w]: 1 for w in ext["wells"]}, ext["max_high_regimes"])
        b.le({q[w]: 1 for w in ext["wells"]}, ext["group_capacity"])

    f = problem["layer2"]["FOPT"]["coefficients"]
    fw = problem["layer2"]["FWIT"]["coefficients"]
    b.le({Z: 1}, (epsilon - fw["intercept"]) / fw["Z"])
    # Scaling the objective leaves its maximizer unchanged.
    objective = np.zeros(len(b.names))
    for i, w in enumerate(wells, 1):
        objective[r[w]] = -f[f"r{i}"] / 20000
    objective[Z2] = -f["Z2"] / 1000
    return b, objective, q, r, regimes


def interpolate(x, nodes, values):
    for j in range(len(nodes) - 1):
        if nodes[j] - 1e-7 <= x <= nodes[j + 1] + 1e-7:
            z = min(1, max(0, (x - nodes[j]) / (nodes[j + 1] - nodes[j])))
            return values[j] * (1 - z) + values[j + 1] * z
    raise ValueError(f"PWL argument {x} outside public nodes")


def evaluate(problem, requested):
    wells = problem["wells"]
    Q = (sum(requested.values()) - 600) / 20
    p = problem["pwl_functions"]
    own = (requested["INJECT3"] - 80) / 20
    own2 = interpolate(own, p["own2_INJECT3"]["nodes"], p["own2_INJECT3"]["values"])
    Q2 = interpolate(Q, p["Q2"]["nodes"], p["Q2"]["values"])
    realized = {}
    for w in wells:
        m = problem["layer1_deficit_models"][w]
        deficit = (m.get("intercept", 0) + m.get("own", 0) * ((requested[w] - 80) / 20)
                   + m.get("Q", 0) * Q + m.get("own2", 0) * own2
                   + m.get("Q2", 0) * Q2)
        realized[w] = requested[w] - min(requested[w], max(0, deficit))
    R = sum(realized.values())
    Z = (R - 600) / 20
    Z2 = interpolate(Z, p["Z2"]["nodes"], p["Z2"]["values"])
    f = problem["layer2"]["FOPT"]["coefficients"]
    fw = problem["layer2"]["FWIT"]["coefficients"]
    FOPT = f["intercept"] + sum(f[f"r{i}"] * (realized[w] - 80) / 20
                                 for i, w in enumerate(wells, 1)) + f["Z2"] * Z2
    FWIT = fw["intercept"] + fw["Z"] * Z
    return realized, R, FOPT, FWIT


def solve(epsilon):
    problem = json.loads(SOURCE.read_text())
    b, objective, q, r, regimes = build(problem, epsilon)
    result = milp(objective, integrality=b.integrality,
                  bounds=Bounds(b.lb, b.ub), constraints=b.matrix(),
                  options={"mip_rel_gap": 1e-9})
    output = {"status": {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded"}.get(result.status, "error"),
              "epsilon_FWIT": epsilon, "requested": None, "realized": None,
              "R": None, "FOPT": None, "FWIT": None,
              "solver_gap": float(result.mip_gap) if getattr(result, "mip_gap", None) is not None else None}
    if result.x is not None:
        requested = {w: float(result.x[k]) for w, k in q.items()}
        realized, R, FOPT, FWIT = evaluate(problem, requested)
        output.update(requested=requested, realized=realized, R=R, FOPT=FOPT, FWIT=FWIT)
        if regimes:
            output["regimes"] = {w: int(round(result.x[k])) for w, k in regimes.items()}
        max_residual = max(abs(realized[w] - result.x[r[w]]) for w in r)
        if max_residual > 1e-5 or FWIT > epsilon + 1e-5:
            output["status"] = "verification_error"
            output["verification_residual"] = max_residual
    elif regimes:
        output["regimes"] = None
    output["solver_message"] = result.message
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        if not math.isfinite(args.epsilon):
            raise ValueError("epsilon must be finite")
        result = solve(args.epsilon)
    except Exception as exc:
        result = {"status": "error", "epsilon_FWIT": args.epsilon if math.isfinite(args.epsilon) else None,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "regimes": None, "error": str(exc)}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
