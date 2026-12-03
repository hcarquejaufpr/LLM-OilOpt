#!/usr/bin/env python3
"""Exact mixed-integer linear model of the public P2 problem."""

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
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integer.append(int(binary))
        return k

    def row(self, coeff, lo=-math.inf, hi=math.inf):
        self.rows.append(coeff)
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def eq(self, coeff, rhs):
        self.row(coeff, rhs, rhs)

    def pwl(self, name, x, spec):
        """One active segment; t is the fraction traversed on that segment."""
        xs, ys = spec["nodes"], spec["values"]
        y = self.var(name)
        segments = [self.var(f"{name}_segment_{j}", binary=True)
                    for j in range(len(xs) - 1)]
        fractions = [self.var(f"{name}_fraction_{j}", lo=0, hi=1)
                     for j in range(len(segments))]
        self.eq({s: 1 for s in segments}, 1)
        for s, t in zip(segments, fractions):
            self.row({t: 1, s: -1}, hi=0)
        xrow, yrow = {x: 1}, {y: 1}
        for j, (s, t) in enumerate(zip(segments, fractions)):
            xrow[s] = -xs[j]
            xrow[t] = -(xs[j + 1] - xs[j])
            yrow[s] = -ys[j]
            yrow[t] = -(ys[j + 1] - ys[j])
        self.eq(xrow, 0)
        self.eq(yrow, 0)
        return y

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                if value:
                    ii.append(i)
                    jj.append(j)
                    vv.append(value)
        matrix = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix, self.row_lower, self.row_upper),
                    options={"mip_rel_gap": 1e-9})


def interpolate(x, spec):
    xs, ys = spec["nodes"], spec["values"]
    if x < xs[0] - 1e-7 or x > xs[-1] + 1e-7:
        raise ValueError("PWL argument outside public nodes")
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    for j in range(len(xs) - 1):
        if x <= xs[j + 1]:
            return ys[j] + (ys[j + 1] - ys[j]) * (x - xs[j]) / (xs[j + 1] - xs[j])
    raise AssertionError("unreachable")


def evaluate(p, q):
    wells, pwls = p["wells"], p["pwl_functions"]
    Q = (sum(q.values()) - 600) / 20
    q2 = interpolate(Q, pwls["Q2"])
    r = {}
    for w in wells:
        model = p["layer1_deficit_models"][w]
        own = (q[w] - 80) / 20
        d = (model.get("intercept", 0) + model.get("own", 0) * own
             + model.get("Q", 0) * Q)
        if w == "INJECT3":
            d += (model["own2"] * interpolate(own, pwls["own2_INJECT3"])
                  + model["Q2"] * q2)
        r[w] = q[w] - min(max(d, 0), q[w])
    R = sum(r.values())
    Z = (R - 600) / 20
    fc = p["layer2"]["FOPT"]["coefficients"]
    fopt = (fc["intercept"]
            + sum(fc[f"r{i}"] * (r[w] - 80) / 20 for i, w in enumerate(wells, 1))
            + fc["Z2"] * interpolate(Z, pwls["Z2"]))
    wc = p["layer2"]["FWIT"]["coefficients"]
    fwit = wc["intercept"] + wc["Z"] * Z
    return r, R, fopt, fwit


def build_and_solve(p, epsilon):
    m = Model()
    wells = p["wells"]
    decision = p["decision_variables"]
    q = {}
    for w in wells:
        if w in decision["fixed"]:
            value = decision["fixed"][w]
            q[w] = m.var(f"q_{w}", value, value)
        else:
            lo, hi = decision["domains"][w]
            q[w] = m.var(f"q_{w}", lo, hi)
    m.row({v: 1 for v in q.values()}, hi=decision["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var("own_INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    pwls = p["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", own3, pwls["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, pwls["Q2"])

    r = {}
    for w in wells:
        d = m.var(f"deficit_{w}")
        model = p["layer1_deficit_models"][w]
        own_coef = model.get("own", 0) / 20
        row = {d: 1, Q: -model.get("Q", 0)}
        if own_coef:
            row[q[w]] = -own_coef
        if w == "INJECT3":
            row[own2] = -model["own2"]
            row[Q2] = -model["Q2"]
        m.eq(row, model.get("intercept", 0) - 80 * own_coef)
        lo, hi = p["deficit_bounds"][w]
        # Outward padding protects decimal bounds from roundoff. These bounds
        # select valid Big-M values; no bounds are placed on d or r.
        L, U = min(lo, 0) - 1e-6, max(hi, 0) + 1e-6
        c = m.var(f"clipped_deficit_{w}", lo=0, hi=U)
        positive = m.var(f"positive_deficit_{w}", binary=True)
        m.row({c: 1, d: -1}, lo=0)
        m.row({c: 1, d: -1, positive: -L}, hi=-L)
        m.row({c: 1, positive: -U}, hi=0)
        r[w] = m.var(f"r_{w}")
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)

    R = m.var("R")
    m.eq({R: 1, **{v: -1 for v in r.values()}}, 0)
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, pwls["Z2"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    frow = {FOPT: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        frow[r[w]] = -fc[f"r{i}"] / 20
    m.eq(frow, fc["intercept"] - 4 * sum(fc[f"r{i}"] for i in range(1, 9)))
    wc = p["layer2"]["FWIT"]["coefficients"]
    m.row({Z: wc["Z"]}, hi=epsilon - wc["intercept"])

    regimes = {}
    extension = p.get("experimental_extension")
    if extension:
        threshold = extension["regime_threshold"]
        m.row({q[w]: 1 for w in extension["wells"]}, hi=extension["group_capacity"])
        for w in extension["wells"]:
            y = m.var(f"regime_{w}", binary=True)
            regimes[w] = y
            lo, hi = decision["domains"][w]
            # y=0: q<=threshold; y=1: q>=threshold.
            m.row({q[w]: 1, y: -(hi - threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold - lo)}, lo=lo)
        m.row({v: 1 for v in regimes.values()}, hi=extension["max_high_regimes"])

    result = m.solve(FOPT)
    if result.x is None or result.status != 0:
        raise RuntimeError(f"MILP failed: status={result.status}, {result.message}")
    requested = {w: float(result.x[q[w]]) for w in wells}
    realized, total, fopt, fwit = evaluate(p, requested)
    if abs(fopt - result.x[FOPT]) > 0.05 or fwit > epsilon + 0.01:
        raise RuntimeError("MILP output fails independent public-function check")
    output = {
        "status": "optimal", "epsilon_FWIT": epsilon,
        "requested": requested, "realized": realized,
        "R": total, "FOPT": fopt, "FWIT": fwit,
        "solver_gap": float(result.mip_gap),
    }
    if extension:
        output["regimes"] = {w: int(round(result.x[v])) for w, v in regimes.items()}
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("--epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    answer = build_and_solve(p, args.epsilon)
    args.output.write_text(json.dumps(answer, indent=2) + "\n")


if __name__ == "__main__":
    main()
