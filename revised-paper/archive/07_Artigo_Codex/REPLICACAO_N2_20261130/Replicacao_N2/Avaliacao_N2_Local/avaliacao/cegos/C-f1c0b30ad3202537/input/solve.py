#!/usr/bin/env python3
"""Exact MILP representation of the public P2 surrogate problem."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


HERE = Path(__file__).resolve().parent
PROBLEM = HERE / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer, self.cost = [], [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lb=-np.inf, ub=np.inf, binary=False, cost=0.0):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lb)
        self.upper.append(1.0 if binary else ub)
        self.integer.append(1 if binary else 0)
        self.cost.append(cost)
        return k

    def row(self, terms, lb=-np.inf, ub=np.inf):
        self.rows.append({k: v for k, v in terms.items() if v != 0})
        self.row_lb.append(lb)
        self.row_ub.append(ub)

    def eq(self, terms, value=0.0):
        self.row(terms, value, value)

    def solve(self):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                rr.append(i)
                cc.append(j)
                vv.append(v)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(
            np.asarray(self.cost),
            integrality=np.asarray(self.integer),
            bounds=Bounds(self.lower, self.upper),
            constraints=LinearConstraint(a, self.row_lb, self.row_ub),
            options={"mip_rel_gap": 1e-8},
        )


def pwl(model, name, x, nodes, values):
    """One active segment and one fraction on that segment: exact graph."""
    if len(nodes) != len(values) or len(nodes) < 2 or any(
        nodes[i + 1] <= nodes[i] for i in range(len(nodes) - 1)
    ):
        raise ValueError(f"Invalid PWL data: {name}")
    active = [model.var(f"{name}.segment.{j}", binary=True) for j in range(len(nodes) - 1)]
    frac = [model.var(f"{name}.fraction.{j}", lb=0, ub=1) for j in range(len(active))]
    y = model.var(f"{name}.value")
    model.eq({j: 1 for j in active}, 1)
    for t, s in zip(frac, active):
        model.row({t: 1, s: -1}, ub=0)
    xrow = {x: 1}
    yrow = {y: 1}
    for j, (s, t) in enumerate(zip(active, frac)):
        xrow[s] = -nodes[j]
        xrow[t] = -(nodes[j + 1] - nodes[j])
        yrow[s] = -values[j]
        yrow[t] = -(values[j + 1] - values[j])
    model.eq(xrow)
    model.eq(yrow)
    return y


def build(data, epsilon):
    model = Model()
    wells = data["wells"]
    fixed = data["decision_variables"]["fixed"]
    domains = data["decision_variables"]["domains"]
    q = {}
    for well in wells:
        lo, hi = ([fixed[well]] * 2) if well in fixed else domains[well]
        q[well] = model.var(f"q.{well}", lb=lo, ub=hi)
    model.row({v: 1 for v in q.values()}, ub=data["decision_variables"]["capacity_requested"])

    Q = model.var("Q")
    model.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    pwls = data["pwl_functions"]
    own3 = model.var("own.INJECT3")
    model.eq({own3: 20, q["INJECT3"]: -1}, -80)
    own3_sq = pwl(model, "own2_INJECT3", own3, **{
        k: pwls["own2_INJECT3"][k] for k in ("nodes", "values")
    })
    Q_sq = pwl(model, "Q2", Q, pwls["Q2"]["nodes"], pwls["Q2"]["values"])

    r = {}
    for well in wells:
        terms = data["layer1_deficit_models"][well]
        if not terms:
            r[well] = q[well]
            continue
        d = model.var(f"deficit.{well}")  # Deliberately no deficit bound.
        c = model.var(f"clipped_deficit.{well}", lb=0)
        r[well] = model.var(f"r.{well}")  # Deliberately no realized bound.
        model.eq({r[well]: 1, q[well]: -1, c: 1})
        # d = intercept + own*(q-80)/20 + Q*Q + own2*PWL + Q2*PWL.
        row = {d: 1}
        if "own" in terms:
            row[q[well]] = -terms["own"] / 20
        if "Q" in terms:
            row[Q] = -terms["Q"]
        if "own2" in terms:
            row[own3_sq] = -terms["own2"]
        if "Q2" in terms:
            row[Q_sq] = -terms["Q2"]
        model.eq(row, terms.get("intercept", 0) - terms.get("own", 0) * 80 / 20)

        lo, hi = data["deficit_bounds"][well]
        q_lo = fixed[well] if well in fixed else domains[well][0]
        if hi >= q_lo:
            raise ValueError(f"Published deficit bound does not justify upper clip redundancy: {well}")
        # Small outward margin only protects decimal rounding in the published bounds.
        lo -= 1e-8
        hi += 1e-8
        b = model.var(f"positive_deficit.{well}", binary=True)
        model.row({c: 1, d: -1}, lb=0)      # c >= d
        model.row({c: 1, b: -hi}, ub=0)     # c <= U*b
        model.row({c: 1, d: -1, b: -lo}, ub=-lo)  # c <= d-L*(1-b)

    Z = model.var("Z")
    zrow = {Z: 20}
    for v in r.values():
        zrow[v] = zrow.get(v, 0) - 1
    model.eq(zrow, -600)
    Z_sq = pwl(model, "Z2", Z, pwls["Z2"]["nodes"], pwls["Z2"]["values"])

    # FWIT = intercept + slope*Z. The equivalent constraint on Z has better scale.
    fc = data["layer2"]["FWIT"]["coefficients"]
    if fc["Z"] <= 0:
        raise ValueError("FWIT slope must be positive for this algebraic constraint")
    model.row({Z: 1}, ub=(epsilon - fc["intercept"]) / fc["Z"])

    oc = data["layer2"]["FOPT"]["coefficients"]
    for i, well in enumerate(wells, 1):
        model.cost[r[well]] += -oc[f"r{i}"] / (20 * 100000)
    model.cost[Z_sq] += -oc["Z2"] / 100000

    ext = data.get("experimental_extension")
    regime = {}
    if ext:
        threshold = ext["regime_threshold"]
        model.row({q[w]: 1 for w in ext["wells"]}, ub=ext["group_capacity"])
        for well in ext["wells"]:
            lo, hi = domains[well]
            y = model.var(f"regime.{well}", binary=True)
            regime[well] = y
            model.row({q[well]: 1, y: -(hi - threshold)}, ub=threshold)
            model.row({q[well]: 1, y: -(threshold - lo)}, lb=lo)
        model.row({y: 1 for y in regime.values()}, ub=ext["max_high_regimes"])
    return model, q, r, regime


def evaluate(data, requested):
    """Independent direct evaluation of the public functions for solution audit."""
    def interp(name, x):
        nodes = data["pwl_functions"][name]["nodes"]
        vals = data["pwl_functions"][name]["values"]
        if x < nodes[0] - 1e-6 or x > nodes[-1] + 1e-6:
            raise ValueError(f"{name} outside public interpolation domain")
        for j in range(len(nodes) - 1):
            if x <= nodes[j + 1] + 1e-12:
                t = (x - nodes[j]) / (nodes[j + 1] - nodes[j])
                return vals[j] + t * (vals[j + 1] - vals[j])
        return vals[-1]

    Q = (sum(requested.values()) - 600) / 20
    out = {}
    for well, q in requested.items():
        m = data["layer1_deficit_models"][well]
        own = (q - 80) / 20
        d = (m.get("intercept", 0) + m.get("own", 0) * own + m.get("Q", 0) * Q
             + m.get("own2", 0) * (interp("own2_INJECT3", own) if "own2" in m else 0)
             + m.get("Q2", 0) * (interp("Q2", Q) if "Q2" in m else 0))
        out[well] = q - min(q, max(0, d))
    R = sum(out.values())
    Z = (R - 600) / 20
    oc = data["layer2"]["FOPT"]["coefficients"]
    FOPT = oc["intercept"] + sum(oc[f"r{i}"] * (out[w] - 80) / 20
                                    for i, w in enumerate(data["wells"], 1)) + oc["Z2"] * interp("Z2", Z)
    fc = data["layer2"]["FWIT"]["coefficients"]
    return out, R, FOPT, fc["intercept"] + fc["Z"] * Z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", required=True)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = {"status": "error", "epsilon_FWIT": None, "requested": None,
              "realized": None, "R": None, "FOPT": None, "FWIT": None, "solver_gap": None}
    try:
        epsilon = float(args.epsilon)
        if not math.isfinite(epsilon):
            raise ValueError("epsilon must be finite")
        result["epsilon_FWIT"] = epsilon
        data = json.loads(PROBLEM.read_text())
        model, q, r, regime = build(data, epsilon)
        sol = model.solve()
        result["status"] = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded"}.get(sol.status, "error")
        result["solver_gap"] = float(sol.mip_gap) if getattr(sol, "mip_gap", None) is not None else None
        if sol.x is not None:
            requested = {w: float(sol.x[k]) for w, k in q.items()}
            realized, R, FOPT, FWIT = evaluate(data, requested)
            # Check the independent calculations against the MILP variables.
            if any(abs(realized[w] - sol.x[k]) > 1e-4 for w, k in r.items()):
                raise RuntimeError("MILP realization disagrees with direct evaluation")
            if FWIT > epsilon + 1e-4:
                raise RuntimeError("MILP violates FWIT after direct evaluation")
            result.update(requested=requested, realized=realized, R=R, FOPT=FOPT, FWIT=FWIT)
            if regime:
                result["regimes"] = {w: int(round(sol.x[k])) for w, k in regime.items()}
        if sol.status not in (0, 2):
            result["message"] = sol.message
    except Exception as exc:
        result.update(status="error", message=f"{type(exc).__name__}: {exc}")
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if result["status"] != "optimal":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
