#!/usr/bin/env python3
"""Solve the public P2 problem as an exact mixed-integer linear model."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


SOURCE = Path(__file__).resolve().parent / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names = []
        self.lower = []
        self.upper = []
        self.integer = []
        self.rows = []
        self.row_lb = []
        self.row_ub = []

    def var(self, name, lb=-np.inf, ub=np.inf, binary=False):
        idx = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lb)
        self.upper.append(1.0 if binary else ub)
        self.integer.append(1 if binary else 0)
        return idx

    def row(self, terms, lb=-np.inf, ub=np.inf):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.row_lb.append(lb)
        self.row_ub.append(ub)

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                rr.append(i)
                cc.append(j)
                vv.append(value)
        A = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsc()
        c = np.zeros(len(self.names))
        for j, value in objective.items():
            c[j] = value
        result = milp(
            c=c,
            integrality=np.asarray(self.integer),
            bounds=Bounds(self.lower, self.upper),
            constraints=LinearConstraint(A, self.row_lb, self.row_ub),
            options={"mip_rel_gap": 1e-10},
        )
        return result


def pwl(model, name, argument, spec):
    """Exact graph: select one segment and interpolate within it."""
    xs, vs = spec["nodes"], spec["values"]
    if len(xs) != len(vs) or len(xs) < 2 or any(a >= b for a, b in zip(xs, xs[1:])):
        raise ValueError(f"Invalid PWL data for {name}")
    value = model.var(f"pwl_{name}")
    segment = [model.var(f"{name}_segment_{j}", binary=True) for j in range(len(xs) - 1)]
    fraction = [model.var(f"{name}_fraction_{j}", lb=0, ub=1) for j in range(len(xs) - 1)]
    model.row({j: 1 for j in segment}, lb=1, ub=1)
    for b, t in zip(segment, fraction):
        model.row({t: 1, b: -1}, ub=0)
    xrow = {argument: 1}
    vrow = {value: 1}
    for j, (b, t) in enumerate(zip(segment, fraction)):
        xrow[b] = -xs[j]
        xrow[t] = -(xs[j + 1] - xs[j])
        vrow[b] = -vs[j]
        vrow[t] = -(vs[j + 1] - vs[j])
    model.row(xrow, lb=0, ub=0)
    model.row(vrow, lb=0, ub=0)
    return value


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    domains = data["decision_variables"]["domains"]
    fixed = data["decision_variables"]["fixed"]
    q = {}
    r = {}
    for well in wells:
        if well in fixed:
            q[well] = m.var(f"q_{well}", fixed[well], fixed[well])
        else:
            q[well] = m.var(f"q_{well}", *domains[well])
        r[well] = m.var(f"r_{well}")
    m.row({v: 1 for v in q.values()}, ub=data["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    Z = m.var("Z")
    own3 = m.var("own_INJECT3")
    m.row({Q: 1, **{v: -1 / 20 for v in q.values()}}, lb=-30, ub=-30)
    m.row({Z: 1, **{v: -1 / 20 for v in r.values()}}, lb=-30, ub=-30)
    m.row({own3: 1, q["INJECT3"]: -1 / 20}, lb=-4, ub=-4)
    pwls = data["pwl_functions"]
    own3_sq = pwl(m, "own2_INJECT3", own3, pwls["own2_INJECT3"])
    Q_sq = pwl(m, "Q2", Q, pwls["Q2"])
    Z_sq = pwl(m, "Z2", Z, pwls["Z2"])

    for well in wells:
        coeff = data["layer1_deficit_models"][well]
        if not coeff:
            m.row({r[well]: 1, q[well]: -1}, lb=0, ub=0)
            continue
        d = m.var(f"deficit_{well}")
        expression = {d: 1}
        if "own" in coeff:
            expression[q[well]] = -coeff["own"] / 20
        if "Q" in coeff:
            expression[Q] = -coeff["Q"]
        if "own2" in coeff:
            expression[own3_sq] = -coeff["own2"]
        if "Q2" in coeff:
            expression[Q_sq] = -coeff["Q2"]
        intercept = coeff.get("intercept", 0) - coeff.get("own", 0) * 4
        m.row(expression, lb=intercept, ub=intercept)

        # The public bounds are used only as valid constants in these indicator
        # inequalities; there are no direct bounds on d or r.
        L, U = data["deficit_bounds"][well]
        if L >= 0:
            m.row({r[well]: 1, q[well]: -1, d: 1}, lb=0, ub=0)
        elif U <= 0:
            m.row({r[well]: 1, q[well]: -1}, lb=0, ub=0)
        else:
            c = m.var(f"clip_{well}", lb=0)
            active = m.var(f"clip_positive_{well}", binary=True)
            m.row({r[well]: 1, q[well]: -1, c: 1}, lb=0, ub=0)
            m.row({c: 1, d: -1}, lb=0)
            m.row({c: 1, active: -U}, ub=0)
            m.row({c: 1, d: -1, active: -L}, ub=-L)

    ext = data["experimental_extension"]
    regimes = {}
    threshold = ext["regime_threshold"]
    for well in ext["wells"]:
        y = m.var(f"regime_{well}", binary=True)
        regimes[well] = y
        upper = domains[well][1]
        m.row({q[well]: 1, y: -(upper - threshold)}, ub=threshold)
        m.row({q[well]: 1, y: -threshold}, lb=0)
    m.row({q[w]: 1 for w in ext["wells"]}, ub=ext["group_capacity"])
    m.row({y: 1 for y in regimes.values()}, ub=ext["max_high_regimes"])

    f = data["layer2"]["FOPT"]["coefficients"]
    objective = {r[w]: -f[f"r{i}"] / 20 for i, w in enumerate(wells, 1)}
    objective[Z_sq] = -f["Z2"]
    fw = data["layer2"]["FWIT"]["coefficients"]
    # Exact algebraic reformulation of FWIT <= epsilon (beta_Z > 0).
    m.row({Z: fw["Z"]}, ub=epsilon - fw["intercept"])
    return m, q, r, regimes, objective


def interpolate(x, spec):
    xs, vs = spec["nodes"], spec["values"]
    for j in range(len(xs) - 1):
        if xs[j] - 1e-7 <= x <= xs[j + 1] + 1e-7:
            t = (x - xs[j]) / (xs[j + 1] - xs[j])
            return vs[j] + t * (vs[j + 1] - vs[j])
    raise ValueError(f"PWL argument {x} is outside its public nodes")


def evaluate(data, requested):
    wells = data["wells"]
    Q = (sum(requested.values()) - 600) / 20
    own3 = (requested["INJECT3"] - 80) / 20
    p = data["pwl_functions"]
    realized = {}
    for well in wells:
        c = data["layer1_deficit_models"][well]
        own = (requested[well] - 80) / 20
        deficit = (c.get("intercept", 0) + c.get("own", 0) * own
                   + c.get("Q", 0) * Q
                   + c.get("own2", 0) * interpolate(own3, p["own2_INJECT3"])
                   + c.get("Q2", 0) * interpolate(Q, p["Q2"]))
        realized[well] = requested[well] - min(requested[well], max(0, deficit))
    R = sum(realized.values())
    Z = (R - 600) / 20
    f = data["layer2"]["FOPT"]["coefficients"]
    FOPT = (f["intercept"]
            + sum(f[f"r{i}"] * (realized[w] - 80) / 20 for i, w in enumerate(wells, 1))
            + f["Z2"] * interpolate(Z, p["Z2"]))
    fw = data["layer2"]["FWIT"]["coefficients"]
    FWIT = fw["intercept"] + fw["Z"] * Z
    return realized, R, FOPT, FWIT


def run(epsilon):
    data = json.loads(SOURCE.read_text())
    m, q, r, regimes, objective = build(data, epsilon)
    result = m.solve(objective)
    output = {"status": "optimal" if result.status == 0 else
              "infeasible" if result.status == 2 else "error",
              "epsilon_FWIT": epsilon,
              "requested": None, "realized": None, "R": None,
              "FOPT": None, "FWIT": None,
              "solver_gap": float(result.mip_gap) if getattr(result, "mip_gap", None) is not None else None,
              "regimes": None}
    if result.status != 0:
        output["solver_message"] = str(result.message)
        return output
    requested = {w: float(result.x[j]) for w, j in q.items()}
    realized, R, FOPT, FWIT = evaluate(data, requested)
    model_r = {w: float(result.x[j]) for w, j in r.items()}
    f = data["layer2"]["FOPT"]["coefficients"]
    model_FOPT = f["intercept"] - 4 * sum(f[f"r{i}"] for i in range(1, 9)) - result.fun
    if any(abs(model_r[w] - realized[w]) > 2e-5 for w in q):
        raise RuntimeError("MILP realized rates disagree with direct public-function evaluation")
    if abs(model_FOPT - FOPT) > 2e-5:
        raise RuntimeError("MILP objective disagrees with direct public-function evaluation")
    if FWIT > epsilon + 2e-5:
        raise RuntimeError("MILP solution violates epsilon after direct evaluation")
    output.update(requested=requested, realized=realized, R=R, FOPT=FOPT, FWIT=FWIT,
                  regimes={w: int(round(result.x[j])) for w, j in regimes.items()})
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("--epsilon must be finite")
    try:
        output = run(args.epsilon)
    except Exception as exc:
        output = {"status": "error", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "regimes": None, "error": f"{type(exc).__name__}: {exc}"}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    if output["status"] == "error":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
