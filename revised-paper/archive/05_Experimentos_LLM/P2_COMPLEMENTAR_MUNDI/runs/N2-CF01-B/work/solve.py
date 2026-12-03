#!/usr/bin/env python3
"""Exact MILP for the public P2 instance; SciPy/HiGHS is the only solver dependency."""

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
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lower=-np.inf, upper=np.inf, binary=False):
        idx = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lower)
        self.upper.append(1 if binary else upper)
        self.integer.append(int(binary))
        return idx

    def row(self, coefficients, lower=-np.inf, upper=np.inf):
        self.rows.append({k: v for k, v in coefficients.items() if v})
        self.row_lb.append(lower)
        self.row_ub.append(upper)

    def equal(self, coefficients, rhs):
        self.row(coefficients, rhs, rhs)

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                ii.append(i)
                jj.append(j)
                vv.append(value)
        matrix = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(
            np.asarray(objective),
            integrality=np.asarray(self.integer),
            bounds=Bounds(self.lower, self.upper),
            constraints=LinearConstraint(matrix, self.row_lb, self.row_ub),
            options={"mip_rel_gap": 1e-9, "time_limit": 90},
        )


def pwl(model, name, arg, spec):
    """One selected segment and its within-segment fraction: exact graph interpolation."""
    xs, ys = spec["nodes"], spec["values"]
    value = model.var(name, min(ys), max(ys))
    binaries, fractions = [], []
    for j in range(len(xs) - 1):
        b = model.var(f"{name}_segment_{j}", binary=True)
        t = model.var(f"{name}_fraction_{j}", 0, 1)
        model.row({t: 1, b: -1}, upper=0)
        binaries.append(b)
        fractions.append(t)
    model.equal({b: 1 for b in binaries}, 1)
    xrow = {arg: 1}
    yrow = {value: 1}
    for j, (b, t) in enumerate(zip(binaries, fractions)):
        xrow[b] = -xs[j]
        xrow[t] = -(xs[j + 1] - xs[j])
        yrow[b] = -ys[j]
        yrow[t] = -(ys[j + 1] - ys[j])
    model.equal(xrow, 0)
    model.equal(yrow, 0)
    return value


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    fixed = data["decision_variables"]["fixed"]
    domains = data["decision_variables"]["domains"]
    q, r = {}, {}
    for w in wells:
        lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
        q[w] = m.var(f"q_{w}", lo, hi)
        r[w] = m.var(f"r_{w}", 0, hi)
    m.row({q[w]: 1 for w in wells}, upper=data["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    m.equal({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own_INJECT3")
    m.equal({own3: 20, q["INJECT3"]: -1}, -80)
    specs = data["pwl_functions"]
    own2 = pwl(m, "own2_INJECT3", own3, specs["own2_INJECT3"])
    Q2 = pwl(m, "Q2", Q, specs["Q2"])

    for w in wells:
        coeff = data["layer1_deficit_models"][w]
        if not coeff:
            m.equal({r[w]: 1, q[w]: -1}, 0)
            continue
        d = m.var(f"deficit_{w}")
        equation = {d: 1, Q: -coeff.get("Q", 0)}
        own_coef = coeff.get("own", 0)
        if own_coef:
            equation[q[w]] = -own_coef / 20
        if w == "INJECT3":
            equation[own2] = -coeff["own2"]
            equation[Q2] = -coeff["Q2"]
        m.equal(equation, coeff.get("intercept", 0) - 4 * own_coef)

        # Public bounds size the disjunction; they are never imposed on d.
        dmin, dmax = data["deficit_bounds"][w]
        qmin = fixed[w] if w in fixed else domains[w][0]
        if dmax >= qmin:
            raise ValueError(f"The public clipping simplification is invalid for {w}")
        clipped = m.var(f"clipped_{w}", 0, fixed[w] if w in fixed else domains[w][1])
        positive = m.var(f"positive_deficit_{w}", binary=True)
        m.row({clipped: 1, d: -1}, lower=0)
        m.row({clipped: 1, d: -1, positive: -dmin}, upper=-dmin)
        m.row({clipped: 1, positive: -dmax}, upper=0)
        m.equal({r[w]: 1, q[w]: -1, clipped: 1}, 0)

    R = m.var("R")
    m.equal({R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = m.var("Z")
    m.equal({Z: 20, R: -1}, -600)
    Z2 = pwl(m, "Z2", Z, specs["Z2"])
    fw = data["layer2"]["FWIT"]["coefficients"]
    # Keep FWIT in the original units to preserve the requested epsilon exactly.
    m.row({Z: fw["Z"]}, upper=epsilon - fw["intercept"])

    regimes = {}
    if "experimental_extension" in data:
        ext = data["experimental_extension"]
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            lo, hi = domains[w]
            y = m.var(f"regime_{w}", binary=True)
            regimes[w] = y
            # y=0 => q<=threshold; y=1 => q>=threshold.
            m.row({q[w]: 1, y: -(hi - threshold)}, upper=threshold)
            m.row({q[w]: 1, y: -(threshold - lo)}, lower=lo)
        m.row({regimes[w]: 1 for w in ext["wells"]}, upper=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, upper=ext["group_capacity"])

    fc = data["layer2"]["FOPT"]["coefficients"]
    objective = np.zeros(len(m.names))
    for i, w in enumerate(wells, 1):
        objective[r[w]] = -fc[f"r{i}"] / 20
    objective[Z2] = -fc["Z2"]
    return m, objective, q, r, R, Z, Z2, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    data = json.loads(DATA.read_text())
    m, objective, q, r, R, Z, Z2, regimes = build(data, args.epsilon)
    result = m.solve(objective)
    if result.x is None:
        raise RuntimeError(f"MILP returned no feasible solution: {result.message}")
    x = result.x
    requested = {w: float(x[q[w]]) for w in data["wells"]}
    realized = {w: float(x[r[w]]) for w in data["wells"]}
    fc = data["layer2"]["FOPT"]["coefficients"]
    fw = data["layer2"]["FWIT"]["coefficients"]
    fopt = fc["intercept"] + sum(
        fc[f"r{i}"] * (realized[w] - 80) / 20 for i, w in enumerate(data["wells"], 1)
    ) + fc["Z2"] * float(x[Z2])
    answer = {
        "status": "optimal" if result.status == 0 else "feasible_time_limit",
        "epsilon_FWIT": args.epsilon,
        "requested": requested,
        "realized": realized,
        "R": float(x[R]),
        "FOPT": float(fopt),
        "FWIT": float(fw["intercept"] + fw["Z"] * x[Z]),
        "solver_gap": float(result.mip_gap) if result.mip_gap is not None else None,
    }
    if regimes:
        answer["regimes"] = {w: int(round(x[j])) for w, j in regimes.items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(answer, indent=2) + "\n")


if __name__ == "__main__":
    main()
