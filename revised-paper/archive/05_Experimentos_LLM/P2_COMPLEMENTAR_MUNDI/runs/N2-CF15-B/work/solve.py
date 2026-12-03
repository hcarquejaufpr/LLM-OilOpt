#!/usr/bin/env python3
"""Exact MILP for the public P2 model. Requires scipy and numpy."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array


ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer, self.cost = [], [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        index = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lo)
        self.ub.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        self.cost.append(0.0)
        return index

    def row(self, coefficients, lo=-math.inf, hi=math.inf):
        self.rows.append({i: float(v) for i, v in coefficients.items() if v})
        self.row_lb.append(lo)
        self.row_ub.append(hi)

    def equal(self, coefficients, value):
        self.row(coefficients, value, value)

    def pwl(self, label, argument, nodes, values):
        """Multiple-choice segment graph, including both endpoints exactly."""
        assert len(nodes) == len(values) and len(nodes) >= 2
        assert all(nodes[j] < nodes[j + 1] for j in range(len(nodes) - 1))
        value = self.var(label)
        segments = [self.var(f"{label}.segment.{j}", binary=True)
                    for j in range(len(nodes) - 1)]
        fractions = [self.var(f"{label}.fraction.{j}", 0.0, 1.0)
                     for j in range(len(nodes) - 1)]
        self.equal({b: 1.0 for b in segments}, 1.0)
        for b, t in zip(segments, fractions):
            self.row({t: 1.0, b: -1.0}, hi=0.0)
        xrow, yrow = {argument: 1.0}, {value: 1.0}
        for j, (b, t) in enumerate(zip(segments, fractions)):
            xrow[b] = -nodes[j]
            xrow[t] = -(nodes[j + 1] - nodes[j])
            yrow[b] = -values[j]
            yrow[t] = -(values[j + 1] - values[j])
        self.equal(xrow, 0.0)
        self.equal(yrow, 0.0)
        return value

    def solve(self):
        ri, ci, data = [], [], []
        for row_number, row in enumerate(self.rows):
            for column, coefficient in row.items():
                ri.append(row_number)
                ci.append(column)
                data.append(coefficient)
        matrix = coo_array((np.asarray(data, dtype=float),
                            (np.asarray(ri, dtype=np.int32),
                             np.asarray(ci, dtype=np.int32))),
                           shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.asarray(self.cost),
                    integrality=np.asarray(self.integer, dtype=np.int32),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(matrix, self.row_lb, self.row_ub),
                    options={"mip_rel_gap": 1e-9, "time_limit": 100.0})


def interpolate(x, function):
    nodes, values = function["nodes"], function["values"]
    if x < nodes[0] - 1e-6 or x > nodes[-1] + 1e-6:
        raise ValueError("reported point lies outside a public PWL graph")
    for j in range(len(nodes) - 1):
        if x <= nodes[j + 1] or j == len(nodes) - 2:
            return values[j] + (values[j + 1] - values[j]) * (x - nodes[j]) / (nodes[j + 1] - nodes[j])


def evaluate(p, q):
    wells = p["wells"]
    pwl = p["pwl_functions"]
    Q = (sum(q.values()) - 600.0) / 20.0
    r = {}
    for w in wells:
        model = p["layer1_deficit_models"][w]
        own = (q[w] - 80.0) / 20.0
        deficit = model.get("intercept", 0.0) + model.get("own", 0.0) * own + model.get("Q", 0.0) * Q
        if w == "INJECT3":
            deficit += model["own2"] * interpolate(own, pwl["own2_INJECT3"])
            deficit += model["Q2"] * interpolate(Q, pwl["Q2"])
        r[w] = q[w] - min(max(deficit, 0.0), q[w])
    R = sum(r.values())
    Z = (R - 600.0) / 20.0
    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = fc["intercept"] + sum(fc[f"r{i}"] * (r[w] - 80.0) / 20.0 for i, w in enumerate(wells, 1))
    FOPT += fc["Z2"] * interpolate(Z, pwl["Z2"])
    wc = p["layer2"]["FWIT"]["coefficients"]
    FWIT = wc["intercept"] + wc["Z"] * Z
    return r, R, FOPT, FWIT


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    dv, pwl = p["decision_variables"], p["pwl_functions"]
    q = {}
    for w in wells:
        if w in dv["fixed"]:
            fixed = dv["fixed"][w]
            q[w] = m.var(f"q.{w}", fixed, fixed)
        else:
            lo, hi = dv["domains"][w]
            q[w] = m.var(f"q.{w}", lo, hi)
    m.row({i: 1.0 for i in q.values()}, hi=dv["capacity_requested"])
    Q = m.var("Q")
    m.equal({Q: 20.0, **{i: -1.0 for i in q.values()}}, -600.0)
    own3 = m.var("own.INJECT3")
    m.equal({own3: 20.0, q["INJECT3"]: -1.0}, -80.0)
    own2 = m.pwl("pwl.own2_INJECT3", own3, pwl["own2_INJECT3"]["nodes"], pwl["own2_INJECT3"]["values"])
    Q2 = m.pwl("pwl.Q2", Q, pwl["Q2"]["nodes"], pwl["Q2"]["values"])
    r = {}
    for w in wells:
        r[w] = m.var(f"r.{w}")
        coefficients = p["layer1_deficit_models"][w]
        if not coefficients:
            m.equal({r[w]: 1.0, q[w]: -1.0}, 0.0)
            continue
        d = m.var(f"deficit.{w}")
        expression = {d: 1.0, Q: -coefficients.get("Q", 0.0)}
        if "own" in coefficients:
            expression[q[w]] = -coefficients["own"] / 20.0
        if w == "INJECT3":
            expression[own2] = -coefficients["own2"]
            expression[Q2] = -coefficients["Q2"]
        m.equal(expression, coefficients.get("intercept", 0.0) - 4.0 * coefficients.get("own", 0.0))
        lower, upper = p["deficit_bounds"][w]
        qlo = dv["fixed"].get(w, dv["domains"].get(w, [None])[0])
        if max(0.0, upper) >= qlo:
            raise ValueError(f"upper clipping requires another branch for {w}")
        a = m.var(f"positive_deficit.{w}", lo=0.0)
        b = m.var(f"deficit_positive.{w}", binary=True)
        m.row({a: 1.0, d: -1.0}, lo=0.0)
        m.row({a: 1.0, d: -1.0, b: -lower}, hi=-lower)
        m.row({a: 1.0, b: -upper}, hi=0.0)
        m.equal({r[w]: 1.0, q[w]: -1.0, a: 1.0}, 0.0)
    R = m.var("R")
    m.equal({R: 1.0, **{i: -1.0 for i in r.values()}}, 0.0)
    Z = m.var("Z")
    m.equal({Z: 20.0, R: -1.0}, -600.0)
    Z2 = m.pwl("pwl.Z2", Z, pwl["Z2"]["nodes"], pwl["Z2"]["values"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    for i, w in enumerate(wells, 1):
        m.cost[r[w]] = -fc[f"r{i}"] / 20.0
    m.cost[Z2] = -fc["Z2"]
    wc = p["layer2"]["FWIT"]["coefficients"]
    m.row({Z: wc["Z"]}, hi=epsilon - wc["intercept"])
    regimes = {}
    if "experimental_extension" in p:
        extension = p["experimental_extension"]
        threshold = extension["regime_threshold"]
        for w in extension["wells"]:
            lo, hi = dv["domains"][w]
            y = m.var(f"regime.{w}", binary=True)
            regimes[w] = y
            m.row({q[w]: 1.0, y: -(hi - threshold)}, hi=threshold)
            m.row({q[w]: 1.0, y: -(threshold - lo)}, lo=lo)
        m.row({i: 1.0 for i in regimes.values()}, hi=extension["max_high_regimes"])
        m.row({q[w]: 1.0 for w in extension["wells"]}, hi=extension["group_capacity"])
    return m, q, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    model, qidx, regimeidx = build(p, args.epsilon)
    result = model.solve()
    output = {"status": "optimal" if result.status == 0 else "infeasible" if result.status == 2 else "limit_or_error",
              "epsilon_FWIT": args.epsilon, "requested": {}, "realized": {},
              "R": None, "FOPT": None, "FWIT": None,
              "solver_gap": None if result.mip_gap is None else float(result.mip_gap)}
    if result.x is not None:
        q = {w: float(result.x[i]) for w, i in qidx.items()}
        r, R, FOPT, FWIT = evaluate(p, q)
        output.update(requested=q, realized=r, R=R, FOPT=FOPT, FWIT=FWIT)
        if regimeidx:
            output["regimes"] = {w: int(round(result.x[i])) for w, i in regimeidx.items()}
    args.output.write_text(json.dumps(output, indent=2) + "\n")
    if result.x is None:
        raise SystemExit(f"MILP {output['status']}: {result.message}")


if __name__ == "__main__":
    main()
