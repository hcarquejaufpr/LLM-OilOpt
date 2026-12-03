#!/usr/bin/env python3
"""Exact MILP for the public P2 problem; requires SciPy/HiGHS."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
P = json.loads((ROOT / "shared/problema_p2_public.json").read_text())


def const(x=0.0):
    return {None: float(x)}


def add(*expressions):
    result = {}
    for expr in expressions:
        for key, value in expr.items():
            result[key] = result.get(key, 0.0) + value
    return result


def mul(expr, scalar):
    return {key: value * scalar for key, value in expr.items()}


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer = [], [], [], []
        self.rows = []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        index = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lo)
        self.ub.append(1.0 if binary else hi)
        self.integer.append(int(binary))
        return {index: 1.0}

    def row(self, expr, lo=-np.inf, hi=np.inf):
        offset = expr.get(None, 0.0)
        self.rows.append(({k: v for k, v in expr.items() if k is not None and v}, lo-offset, hi-offset))

    def pwl(self, name, argument, spec):
        xs, ys = spec["nodes"], spec["values"]
        segments = [self.var(f"{name}.segment.{j}", binary=True) for j in range(len(xs)-1)]
        fractions = [self.var(f"{name}.fraction.{j}", lo=0, hi=1) for j in range(len(xs)-1)]
        output = self.var(f"{name}.value")
        self.row(add(*segments), lo=1, hi=1)
        for fraction, segment in zip(fractions, segments):
            self.row(add(fraction, mul(segment, -1)), hi=0)
        xgraph = add(*(add(mul(s, xs[j]), mul(f, xs[j+1]-xs[j]))
                       for j, (s, f) in enumerate(zip(segments, fractions))))
        ygraph = add(*(add(mul(s, ys[j]), mul(f, ys[j+1]-ys[j]))
                       for j, (s, f) in enumerate(zip(segments, fractions))))
        self.row(add(argument, mul(xgraph, -1)), lo=0, hi=0)
        self.row(add(output, mul(ygraph, -1)), lo=0, hi=0)
        return output

    def solve(self, objective):
        ri, ci, data, lows, highs = [], [], [], [], []
        for i, (row, lo, hi) in enumerate(self.rows):
            lows.append(lo)
            highs.append(hi)
            for j, value in row.items():
                ri.append(i); ci.append(j); data.append(value)
        matrix = coo_matrix((data, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for j, value in objective.items():
            if j is not None:
                c[j] = -value / 100000.0
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(matrix, lows, highs),
                    options={"mip_rel_gap": 1e-9})


def evaluate(q):
    def interp(x, spec):
        nodes, values = spec["nodes"], spec["values"]
        for j in range(len(nodes)-1):
            if x <= nodes[j+1] + 1e-9:
                return values[j] + (values[j+1]-values[j]) * (x-nodes[j]) / (nodes[j+1]-nodes[j])
        raise ValueError("PWL argument outside public nodes")
    Q = (sum(q.values())-600)/20
    r = {}
    for w in P["wells"]:
        own = (q[w]-80)/20
        coeff = P["layer1_deficit_models"][w]
        d = coeff.get("intercept", 0) + coeff.get("own", 0)*own + coeff.get("Q", 0)*Q
        if w == "INJECT3":
            d += coeff["own2"]*interp(own, P["pwl_functions"]["own2_INJECT3"])
            d += coeff["Q2"]*interp(Q, P["pwl_functions"]["Q2"])
        r[w] = q[w] - min(max(d, 0), q[w])
    R = sum(r.values())
    Z = (R-600)/20
    fc = P["layer2"]["FOPT"]["coefficients"]
    fopt = fc["intercept"] + sum(fc[f"r{i}"]*(r[w]-80)/20
                                    for i, w in enumerate(P["wells"], 1))
    fopt += fc["Z2"]*interp(Z, P["pwl_functions"]["Z2"])
    fw = P["layer2"]["FWIT"]["coefficients"]
    fwit = fw["intercept"] + fw["Z"]*Z
    return r, R, fopt, fwit


def build(epsilon):
    m = Model()
    wells = P["wells"]
    fixed = P["decision_variables"]["fixed"]
    domains = P["decision_variables"]["domains"]
    q = {w: const(fixed[w]) if w in fixed else m.var(f"q.{w}", *domains[w]) for w in wells}
    Q = mul(add(*(q[w] for w in wells), const(-600)), 1/20)
    m.row(add(*(q[w] for w in wells)), hi=P["decision_variables"]["capacity_requested"])
    own3 = mul(add(q["INJECT3"], const(-80)), 1/20)
    own2 = m.pwl("own2_INJECT3", own3, P["pwl_functions"]["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, P["pwl_functions"]["Q2"])
    r = {}
    for w in wells:
        coeff = P["layer1_deficit_models"][w]
        if not coeff:
            r[w] = q[w]
            continue
        own = mul(add(q[w], const(-80)), 1/20)
        deficit = add(const(coeff.get("intercept", 0)),
                      mul(own, coeff.get("own", 0)), mul(Q, coeff.get("Q", 0)))
        if w == "INJECT3":
            deficit = add(deficit, mul(own2, coeff["own2"]), mul(Q2, coeff["Q2"]))
        low, high = P["deficit_bounds"][w]
        # A small outward margin protects the supplied conservative bounds
        # against floating-point rounding; these are Big-M values, not bounds on d.
        low -= 1e-6
        high += 1e-6
        assert high < (fixed[w] if w in fixed else domains[w][0])
        positive = m.var(f"positive.{w}", binary=True)
        clipped = m.var(f"clipped.{w}", lo=0)
        r[w] = m.var(f"r.{w}", lo=0)
        m.row(add(clipped, mul(deficit, -1)), lo=0)
        m.row(add(clipped, mul(positive, -high)), hi=0)
        m.row(add(clipped, mul(deficit, -1), mul(positive, -low)), hi=-low)
        m.row(add(r[w], mul(q[w], -1), clipped), lo=0, hi=0)
    R = add(*(r[w] for w in wells))
    Z = mul(add(R, const(-600)), 1/20)
    Z2 = m.pwl("Z2", Z, P["pwl_functions"]["Z2"])
    fc = P["layer2"]["FOPT"]["coefficients"]
    fopt = add(const(fc["intercept"]),
               *(mul(add(r[w], const(-80)), fc[f"r{i}"]/20)
                 for i, w in enumerate(wells, 1)), mul(Z2, fc["Z2"]))
    fw = P["layer2"]["FWIT"]["coefficients"]
    fwit = add(const(fw["intercept"]), mul(Z, fw["Z"]))
    m.row(fwit, hi=epsilon)
    regimes = {}
    if "experimental_extension" in P:
        ext = P["experimental_extension"]
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            y = m.var(f"regime.{w}", binary=True)
            regimes[w] = y
            lo, hi = domains[w]
            # q <= threshold + (hi-threshold)y; q >= lo + (threshold-lo)y.
            m.row(add(q[w], mul(y, -(hi-threshold))), hi=threshold)
            m.row(add(q[w], mul(y, -(threshold-lo))), lo=lo)
        m.row(add(*regimes.values()), hi=ext["max_high_regimes"])
        m.row(add(*(q[w] for w in ext["wells"])), hi=ext["group_capacity"])
    return m, q, r, fopt, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    m, qexpr, rexpr, objective, regimes = build(args.epsilon)
    result = m.solve(objective)
    if result.x is None or result.status != 0:
        raise RuntimeError(f"MILP status {result.status}: {result.message}")
    def value(expr):
        return expr.get(None, 0.0) + sum(coef*result.x[i] for i, coef in expr.items() if i is not None)
    q = {w: value(qexpr[w]) for w in P["wells"]}
    r, R, fopt, fwit = evaluate(q)
    if fwit > args.epsilon + 1e-4:
        raise RuntimeError("recomputed FWIT exceeds epsilon")
    if abs(value(objective)-fopt) > 0.01:
        raise RuntimeError("MILP objective and public function disagree")
    output = {"status": "optimal", "epsilon_FWIT": args.epsilon,
              "requested": q, "realized": r, "R": R,
              "FOPT": fopt, "FWIT": fwit,
              "solver_gap": float(result.mip_gap)}
    if regimes:
        output["regimes"] = {w: int(round(value(y))) for w, y in regimes.items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
