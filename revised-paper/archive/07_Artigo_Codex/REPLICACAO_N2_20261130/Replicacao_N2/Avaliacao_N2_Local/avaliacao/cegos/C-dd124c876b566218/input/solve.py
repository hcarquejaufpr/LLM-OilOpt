#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 problem; requires SciPy/HiGHS."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


HERE = Path(__file__).resolve().parent
PUBLIC = HERE / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer, self.cost = [], [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lb=-math.inf, ub=math.inf, binary=False, cost=0.0):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lb)
        self.ub.append(1.0 if binary else ub)
        self.integer.append(1 if binary else 0)
        self.cost.append(cost)
        return i

    def add(self, terms, lb=-math.inf, ub=math.inf):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.row_lb.append(lb)
        self.row_ub.append(ub)

    def solve(self):
        rr, cc, vv = [], [], []
        for row, terms in enumerate(self.rows):
            for col, value in terms.items():
                rr.append(row)
                cc.append(col)
                vv.append(value)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.asarray(self.cost), integrality=np.asarray(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(a, self.row_lb, self.row_ub),
                    options={"mip_rel_gap": 1e-9})


def pwl(m, name, argument, nodes, values):
    """Exact graph of continuous piecewise linear interpolation, no extrapolation."""
    if len(nodes) != len(values) or len(nodes) < 2 or any(b <= a for a, b in zip(nodes, nodes[1:])):
        raise ValueError(f"invalid PWL nodes: {name}")
    n = len(nodes)
    lam = [m.var(f"{name}.lambda[{j}]", 0, 1) for j in range(n)]
    seg = [m.var(f"{name}.segment[{j}]", binary=True) for j in range(n - 1)]
    value = m.var(f"{name}.value")
    m.add({j: 1 for j in lam}, lb=1, ub=1)
    m.add({j: 1 for j in seg}, lb=1, ub=1)
    m.add({argument: 1, **{j: -nodes[k] for k, j in enumerate(lam)}}, lb=0, ub=0)
    m.add({value: 1, **{j: -values[k] for k, j in enumerate(lam)}}, lb=0, ub=0)
    for k, j in enumerate(lam):
        row = {j: 1}
        if k:
            row[seg[k - 1]] = -1
        if k < n - 1:
            row[seg[k]] = -1
        m.add(row, ub=0)
    return value


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    domains = data["decision_variables"]["domains"]
    q, r, d, c, positive = {}, {}, {}, {}, {}
    for well in wells:
        lower, upper = ([data["decision_variables"]["fixed"][well]] * 2
                        if well in data["decision_variables"]["fixed"] else domains[well])
        q[well] = m.var(f"q.{well}", lower, upper)
        r[well] = m.var(f"r.{well}")
        d[well] = m.var(f"deficit.{well}")
        c[well] = m.var(f"clip.{well}", 0)
        m.add({r[well]: 1, q[well]: -1, c[well]: 1}, lb=0, ub=0)
    m.add({j: 1 for j in q.values()}, ub=data["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    Z = m.var("Z")
    R = m.var("R")
    m.add({Q: 20, **{j: -1 for j in q.values()}}, lb=-600, ub=-600)
    m.add({R: 1, **{j: -1 for j in r.values()}}, lb=0, ub=0)
    m.add({Z: 20, R: -1}, lb=-600, ub=-600)

    pwls = data["pwl_functions"]
    Q2 = pwl(m, "Q2", Q, pwls["Q2"]["nodes"], pwls["Q2"]["values"])
    Z2 = pwl(m, "Z2", Z, pwls["Z2"]["nodes"], pwls["Z2"]["values"])
    own3 = m.var("own.INJECT3")
    m.add({own3: 20, q["INJECT3"]: -1}, lb=-80, ub=-80)
    own2 = pwl(m, "own2_INJECT3", own3, pwls["own2_INJECT3"]["nodes"], pwls["own2_INJECT3"]["values"])

    for well in wells:
        coef = data["layer1_deficit_models"][well]
        row = {d[well]: 1}
        intercept = coef.get("intercept", 0)
        if "Q" in coef:
            row[Q] = -coef["Q"]
        if "Q2" in coef:
            row[Q2] = -coef["Q2"]
        if "own" in coef:
            if well == "INJECT3":
                row[own3] = -coef["own"]
            else:
                row[q[well]] = -coef["own"] / 20
                intercept -= 4 * coef["own"]
        if "own2" in coef:
            row[own2] = -coef["own2"]
        m.add(row, lb=intercept, ub=intercept)

        # Public interval bounds imply deficit < min(q) for every well.
        # Therefore clip(deficit, 0, q) = max(deficit, 0) on the full domain.
        lower, upper = data["deficit_bounds"][well]
        q_min = (data["decision_variables"]["fixed"].get(well)
                 or domains[well][0])
        if not upper < q_min:
            raise ValueError(f"clipping reduction invalid for {well}")
        if lower == upper == 0:
            m.add({c[well]: 1}, lb=0, ub=0)
        else:
            positive[well] = m.var(f"positive.{well}", binary=True)
            z = positive[well]
            m.add({c[well]: 1, d[well]: -1}, lb=0)
            m.add({c[well]: 1, z: -max(0.0, upper)}, ub=0)
            m.add({c[well]: 1, d[well]: -1, z: -lower}, ub=-lower)

    extension = data.get("experimental_extension")
    regimes = {}
    if extension:
        threshold = extension["regime_threshold"]
        for well in extension["wells"]:
            regimes[well] = m.var(f"regime.{well}", binary=True)
            lo, hi = domains[well]
            y = regimes[well]
            # y=0: q<=threshold; y=1: q>=threshold. Equality is shared.
            m.add({q[well]: 1, y: -(hi - threshold)}, ub=threshold)
            m.add({q[well]: 1, y: -(threshold - lo)}, lb=lo)
        m.add({j: 1 for j in regimes.values()}, ub=extension["max_high_regimes"])
        m.add({q[w]: 1 for w in extension["wells"]}, ub=extension["group_capacity"])

    fc = data["layer2"]["FOPT"]["coefficients"]
    # A positive objective scaling improves numerics without changing optima.
    scale = 100000.0
    for k, well in enumerate(wells, 1):
        m.cost[r[well]] = -fc[f"r{k}"] / (20 * scale)
    m.cost[Z2] = -fc["Z2"] / scale
    wc = data["layer2"]["FWIT"]["coefficients"]
    m.add({Z: wc["Z"]}, ub=epsilon - wc["intercept"])
    return m, q, r, R, regimes


def evaluate(data, requested, realized):
    z = (sum(realized.values()) - 600) / 20
    fn = data["pwl_functions"]["Z2"]
    nodes, values = fn["nodes"], fn["values"]
    if z < nodes[0] - 1e-7 or z > nodes[-1] + 1e-7:
        raise ValueError("Z outside public interpolation domain")
    z = min(max(z, nodes[0]), nodes[-1])
    j = next((i for i in range(len(nodes) - 1) if z <= nodes[i + 1]), len(nodes) - 2)
    z2 = values[j] + (values[j + 1] - values[j]) * (z - nodes[j]) / (nodes[j + 1] - nodes[j])
    fc = data["layer2"]["FOPT"]["coefficients"]
    fopt = fc["intercept"] + sum(fc[f"r{i}"] * (realized[w] - 80) / 20
                                      for i, w in enumerate(data["wells"], 1)) + fc["Z2"] * z2
    wc = data["layer2"]["FWIT"]["coefficients"]
    return fopt, wc["intercept"] + wc["Z"] * z


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    out = {"status": "error", "epsilon_FWIT": args.epsilon if math.isfinite(args.epsilon) else None, "requested": None,
           "realized": None, "R": None, "FOPT": None, "FWIT": None,
           "solver_gap": None, "regimes": None}
    try:
        if not math.isfinite(args.epsilon):
            raise ValueError("epsilon must be finite")
        data = json.loads(PUBLIC.read_text())
        m, q, r, R, regimes = build(data, args.epsilon)
        result = m.solve()
        out["status"] = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded"}.get(result.status, "error")
        out["solver_message"] = result.message
        if result.x is not None:
            x = result.x
            out["requested"] = {w: float(x[j]) for w, j in q.items()}
            out["realized"] = {w: float(x[j]) for w, j in r.items()}
            out["R"] = float(sum(out["realized"].values()))
            out["FOPT"], out["FWIT"] = evaluate(data, out["requested"], out["realized"])
            out["solver_gap"] = float(result.mip_gap) if result.mip_gap is not None else None
            out["regimes"] = {w: int(round(x[j])) for w, j in regimes.items()} if regimes else None
    except Exception as exc:
        out["status"] = "error"
        out["error"] = f"{type(exc).__name__}: {exc}"
    Path(args.output).write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    if out["status"] != "optimal":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
