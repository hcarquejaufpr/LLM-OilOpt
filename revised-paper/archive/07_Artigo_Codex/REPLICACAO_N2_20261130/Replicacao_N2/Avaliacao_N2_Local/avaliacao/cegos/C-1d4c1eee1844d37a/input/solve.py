#!/usr/bin/env python3
"""Exact MILP for the public P2 problem (SciPy/HiGHS)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integrality = [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lb=-np.inf, ub=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lb)
        self.upper.append(1 if binary else ub)
        self.integrality.append(1 if binary else 0)
        return i

    def row(self, terms, lb=-np.inf, ub=np.inf):
        self.rows.append({i: v for i, v in terms.items() if v})
        self.row_lb.append(lb)
        self.row_ub.append(ub)

    def equal(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for j, row in enumerate(self.rows):
            for i, v in row.items():
                rr.append(j)
                cc.append(i)
                vv.append(v)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for i, v in objective.items():
            c[i] = -v
        return milp(c, integrality=np.array(self.integrality),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix, self.row_lb, self.row_ub),
                    options={"mip_rel_gap": 1e-9})


def pwl(model, label, argument, spec):
    """Disaggregated segment formulation of the entire interpolated graph."""
    xs, ys = spec["nodes"], spec["values"]
    if len(xs) != len(ys) or len(xs) < 2 or any(b <= a for a, b in zip(xs, xs[1:])):
        raise ValueError(f"Invalid PWL nodes: {label}")
    value = model.var(f"{label}_value")
    segments = [model.var(f"{label}_segment_{j}", binary=True) for j in range(len(xs)-1)]
    fractions = [model.var(f"{label}_fraction_{j}", lb=0) for j in range(len(xs)-1)]
    model.equal({j: 1 for j in segments}, 1)
    for z, t in zip(segments, fractions):
        model.row({t: 1, z: -1}, ub=0)
    x_row = {argument: 1}
    y_row = {value: 1}
    for j, (z, t) in enumerate(zip(segments, fractions)):
        x_row[z] = -xs[j]
        x_row[t] = -(xs[j+1]-xs[j])
        y_row[z] = -ys[j]
        y_row[t] = -(ys[j+1]-ys[j])
    model.equal(x_row, 0)
    model.equal(y_row, 0)
    return value


def construct(p, epsilon):
    m = Model()
    wells = p["wells"]
    fixed = p["decision_variables"]["fixed"]
    domains = p["decision_variables"]["domains"]
    q = {w: m.var(f"q_{w}", *( (fixed[w], fixed[w]) if w in fixed else domains[w] )) for w in wells}
    r = {w: m.var(f"r_{w}") for w in wells}
    m.row({v: 1 for v in q.values()}, ub=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.equal({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var("own_INJECT3")
    m.equal({own3: 20, q["INJECT3"]: -1}, -80)
    own2 = pwl(m, "own2_INJECT3", own3, p["pwl_functions"]["own2_INJECT3"])
    Q2 = pwl(m, "Q2", Q, p["pwl_functions"]["Q2"])

    for w in wells:
        coefficients = p["layer1_deficit_models"][w]
        if not coefficients:
            m.equal({r[w]: 1, q[w]: -1}, 0)
            continue
        d = m.var(f"deficit_{w}")
        equation = {d: 1, q[w]: -coefficients.get("own", 0)/20,
                    Q: -coefficients.get("Q", 0)}
        if w == "INJECT3":
            equation[own2] = -coefficients["own2"]
            equation[Q2] = -coefficients["Q2"]
        rhs = coefficients.get("intercept", 0) - 4*coefficients.get("own", 0)
        m.equal(equation, rhs)
        dlo, dhi = p["deficit_bounds"][w]
        qlo = fixed[w] if w in fixed else domains[w][0]
        if dhi >= qlo:
            raise ValueError(f"Upper clipping cannot be ruled out for {w}")
        # With d < q throughout the domain, clip(d,0,q) = max(d,0).
        loss = m.var(f"clipped_deficit_{w}")
        active = m.var(f"positive_deficit_{w}", binary=True)
        m.row({loss: 1, d: -1}, lb=0)
        m.row({loss: 1}, lb=0)
        m.row({loss: 1, d: -1, active: max(0, -dlo)}, ub=max(0, -dlo))
        m.row({loss: 1, active: -max(0, dhi)}, ub=0)
        m.equal({r[w]: 1, q[w]: -1, loss: 1}, 0)

    Z = m.var("Z")
    m.equal({Z: 20, **{v: -1 for v in r.values()}}, -600)
    Z2 = pwl(m, "Z2", Z, p["pwl_functions"]["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    m.row({Z: fw["Z"]}, ub=epsilon-fw["intercept"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    objective = {r[w]: fc[f"r{i}"]/20 for i, w in enumerate(wells, 1)}
    objective[Z2] = fc["Z2"]

    regimes = {}
    if "experimental_extension" in p:
        e = p["experimental_extension"]
        threshold = e["regime_threshold"]
        for w in e["wells"]:
            lo, hi = domains[w]
            y = m.var(f"regime_{w}", binary=True)
            regimes[w] = y
            m.row({q[w]: 1, y: -(hi-threshold)}, ub=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lb=lo)
        m.row({regimes[w]: 1 for w in e["wells"]}, ub=e["max_high_regimes"])
        m.row({q[w]: 1 for w in e["wells"]}, ub=e["group_capacity"])
    return m, q, r, Z, Z2, objective, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads((ROOT / "shared/problema_p2_public.json").read_text())
    m, q, r, Z, Z2, objective, regimes = construct(p, args.epsilon)
    result = m.solve(objective)
    if result.status == 2:
        output = {"status": "infeasible", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None}
        if regimes:
            output["regimes"] = None
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(output, indent=2) + "\n")
        return
    if result.status != 0 or result.x is None:
        raise RuntimeError(f"MILP status {result.status}: {result.message}")
    x = result.x
    requested = {w: float(x[i]) for w, i in q.items()}
    realized = {w: float(x[i]) for w, i in r.items()}
    fc = p["layer2"]["FOPT"]["coefficients"]
    fw = p["layer2"]["FWIT"]["coefficients"]
    fopt = fc["intercept"] + sum(fc[f"r{i}"]*(realized[w]-80)/20 for i, w in enumerate(p["wells"], 1)) + fc["Z2"]*x[Z2]
    fwit = fw["intercept"] + fw["Z"]*x[Z]
    output = {"status": "optimal", "epsilon_FWIT": args.epsilon,
              "requested": requested, "realized": realized,
              "R": sum(realized.values()), "FOPT": float(fopt),
              "FWIT": float(fwit), "solver_gap": float(result.mip_gap)}
    if regimes:
        output["regimes"] = {w: int(round(x[i])) for w, i in regimes.items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
