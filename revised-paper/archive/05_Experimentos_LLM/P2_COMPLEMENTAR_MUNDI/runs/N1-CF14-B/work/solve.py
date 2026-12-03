#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 problem."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer, self.cost = [], [], [], [], []
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lower=-np.inf, upper=np.inf, binary=False, cost=0.0):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lower)
        self.upper.append(1.0 if binary else upper)
        self.integer.append(1 if binary else 0)
        self.cost.append(cost)
        return k

    def row(self, terms, lower=-np.inf, upper=np.inf):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.row_lower.append(lower)
        self.row_upper.append(upper)

    def equal(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, label, x, table):
        """Disaggregated segment graph: one active interval, local coordinate in [0,1]."""
        nodes, values = table["nodes"], table["values"]
        assert len(nodes) == len(values) and len(nodes) >= 2
        assert all(nodes[j] < nodes[j + 1] for j in range(len(nodes) - 1))
        y = self.var(label + "_value")
        b = [self.var(f"{label}_segment_{j}", binary=True) for j in range(len(nodes) - 1)]
        t = [self.var(f"{label}_position_{j}", lower=0) for j in range(len(b))]
        self.equal({j: 1 for j in b}, 1)
        for bj, tj in zip(b, t):
            self.row({tj: 1, bj: -1}, upper=0)
        xt = {x: 1}
        yt = {y: 1}
        for j, (bj, tj) in enumerate(zip(b, t)):
            xt[bj] = -nodes[j]
            xt[tj] = -(nodes[j + 1] - nodes[j])
            yt[bj] = -values[j]
            yt[tj] = -(values[j + 1] - values[j])
        self.equal(xt, 0)
        self.equal(yt, 0)
        return y

    def solve(self):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                rr.append(i)
                cc.append(j)
                vv.append(value)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(
            np.array(self.cost), integrality=np.array(self.integer),
            bounds=Bounds(self.lower, self.upper),
            constraints=LinearConstraint(a, self.row_lower, self.row_upper),
            options={"mip_rel_gap": 1e-9},
        )


def build(problem, epsilon):
    m = Model()
    wells = problem["wells"]
    domains = problem["decision_variables"]["domains"]
    fixed = problem["decision_variables"]["fixed"]
    q = {}
    for w in wells:
        lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
        q[w] = m.var("q_" + w, lo, hi)
    m.row({q[w]: 1 for w in wells}, upper=problem["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    m.equal({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own_INJECT3")
    m.equal({own3: 20, q["INJECT3"]: -1}, -80)
    own2 = m.pwl("own2_INJECT3", own3, problem["pwl_functions"]["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, problem["pwl_functions"]["Q2"])

    r = {}
    for w in wells:
        spec = problem["layer1_deficit_models"][w]
        if not spec:
            r[w] = q[w]
            continue
        d = m.var("deficit_" + w)
        expr = {d: 1, Q: -spec.get("Q", 0)}
        if "own" in spec:
            expr[q[w]] = -spec["own"] / 20
        if "own2" in spec:
            expr[own2] = -spec["own2"]
        if "Q2" in spec:
            expr[Q2] = -spec["Q2"]
        m.equal(expr, spec.get("intercept", 0) - spec.get("own", 0) * 4)

        L, U = problem["deficit_bounds"][w]
        q_min = fixed[w] if w in fixed else domains[w][0]
        if not (L <= 0 <= U and U < q_min):
            raise ValueError(f"Cannot validate clipping Big M for {w}")
        c = m.var("clipped_deficit_" + w, lower=0)
        active = m.var("positive_deficit_" + w, binary=True)
        m.row({c: 1, d: -1}, lower=0)
        m.row({c: 1, d: -1, active: -L}, upper=-L)
        m.row({c: 1, active: -U}, upper=0)
        r[w] = m.var("r_" + w)
        m.equal({r[w]: 1, q[w]: -1, c: 1}, 0)

    R = m.var("R")
    m.equal({R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = m.var("Z")
    m.equal({Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, problem["pwl_functions"]["Z2"])
    fw = problem["layer2"]["FWIT"]["coefficients"]
    fopt = problem["layer2"]["FOPT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.equal({FWIT: 1, Z: -fw["Z"]}, fw["intercept"])
    m.row({FWIT: 1}, upper=epsilon)
    FOPT = m.var("FOPT", cost=-1)
    opt_expr = {FOPT: 1, Z2: -fopt["Z2"]}
    for i, w in enumerate(wells, 1):
        opt_expr[r[w]] = -fopt[f"r{i}"] / 20
    m.equal(opt_expr, fopt["intercept"] - 4 * sum(fopt[f"r{i}"] for i in range(1, len(wells) + 1)))

    regimes = {}
    if "experimental_extension" in problem:
        ext = problem["experimental_extension"]
        for w in ext["wells"]:
            lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
            threshold = ext["regime_threshold"]
            b = m.var("regime_" + w, binary=True)
            regimes[w] = b
            # b=0 => q<=threshold; b=1 => q>=threshold.
            m.row({q[w]: 1, b: -(hi - threshold)}, upper=threshold)
            m.row({q[w]: 1, b: -(threshold - lo)}, lower=lo)
        m.row({b: 1 for b in regimes.values()}, upper=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, upper=ext["group_capacity"])
    return m, q, r, regimes


def interpolate(x, table):
    xs, ys = table["nodes"], table["values"]
    if x < xs[0] - 1e-5 or x > xs[-1] + 1e-5:
        raise ValueError("Solution lies outside a public interpolation table")
    for j in range(len(xs) - 1):
        if x <= xs[j + 1] + 1e-12:
            return ys[j] + (ys[j + 1] - ys[j]) * (x - xs[j]) / (xs[j + 1] - xs[j])
    return ys[-1]


def evaluate(problem, requested):
    wells = problem["wells"]
    tables = problem["pwl_functions"]
    Q = (sum(requested.values()) - 600) / 20
    realized = {}
    for w in wells:
        spec = problem["layer1_deficit_models"][w]
        own = (requested[w] - 80) / 20
        d = spec.get("intercept", 0) + spec.get("own", 0) * own + spec.get("Q", 0) * Q
        if "own2" in spec:
            d += spec["own2"] * interpolate(own, tables["own2_INJECT3"])
        if "Q2" in spec:
            d += spec["Q2"] * interpolate(Q, tables["Q2"])
        realized[w] = requested[w] - min(max(d, 0), requested[w])
    R = sum(realized.values())
    Z = (R - 600) / 20
    fc = problem["layer2"]["FOPT"]["coefficients"]
    wc = problem["layer2"]["FWIT"]["coefficients"]
    FOPT = fc["intercept"] + sum(fc[f"r{i}"] * (realized[w] - 80) / 20 for i, w in enumerate(wells, 1)) + fc["Z2"] * interpolate(Z, tables["Z2"])
    FWIT = wc["intercept"] + wc["Z"] * Z
    return realized, R, FOPT, FWIT


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    problem = json.loads(DATA.read_text())
    model, q, r, regimes = build(problem, args.epsilon)
    result = model.solve()
    if result.x is None or result.status != 0:
        output = {
            "status": "infeasible" if result.status == 2 else "solver_error",
            "epsilon_FWIT": args.epsilon, "requested": None, "realized": None,
            "R": None, "FOPT": None, "FWIT": None, "solver_gap": None,
            "message": result.message,
        }
        if regimes:
            output["regimes"] = None
        args.output.write_text(json.dumps(output, indent=2) + "\n")
        if result.status != 2:
            raise SystemExit(2)
        return
    requested = {w: float(result.x[k]) for w, k in q.items()}
    realized, R, FOPT, FWIT = evaluate(problem, requested)
    if any(abs(realized[w] - result.x[k]) > 2e-4 for w, k in r.items()):
        raise RuntimeError("MILP and direct function evaluation disagree")
    if FWIT > args.epsilon + 1e-3:
        raise RuntimeError("Reported point violates epsilon")
    output = {
        "status": "optimal", "epsilon_FWIT": args.epsilon,
        "requested": requested, "realized": realized,
        "R": R, "FOPT": FOPT, "FWIT": FWIT,
        "solver_gap": float(result.mip_gap),
    }
    if regimes:
        output["regimes"] = {w: int(round(result.x[k])) for w, k in regimes.items()}
    args.output.write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
