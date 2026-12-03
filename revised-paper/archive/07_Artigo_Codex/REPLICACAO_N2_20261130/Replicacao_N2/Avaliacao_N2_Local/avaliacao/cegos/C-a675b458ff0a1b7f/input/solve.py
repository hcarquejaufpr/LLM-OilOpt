#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 problem; requires SciPy with HiGHS."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


HERE = Path(__file__).resolve().parent
SOURCE = HERE / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer, self.cost = [], [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lower=-np.inf, upper=np.inf, binary=False, cost=0):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(lower)
        self.ub.append(upper)
        self.integer.append(1 if binary else 0)
        self.cost.append(cost)
        return i

    def row(self, terms, lower=-np.inf, upper=np.inf):
        self.rows.append({i: v for i, v in terms.items() if v != 0})
        self.row_lb.append(lower)
        self.row_ub.append(upper)

    def equal(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def solve(self):
        rr, cc, vv = [], [], []
        for k, row in enumerate(self.rows):
            for i, value in row.items():
                rr.append(k)
                cc.append(i)
                vv.append(value)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.array(self.cost), integrality=np.array(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(matrix, self.row_lb, self.row_ub),
                    options={"mip_rel_gap": 1e-9})


def pwl(model, name, x, nodes, values):
    """Disaggregated segment formulation of the complete interpolated graph."""
    if len(nodes) != len(values) or len(nodes) < 2 or any(
            a >= b for a, b in zip(nodes, nodes[1:])):
        raise ValueError("Invalid PWL nodes: " + name)
    f = model.var(name + ".value")
    seg = [model.var(f"{name}.segment.{j}", 0, 1, binary=True)
           for j in range(len(nodes)-1)]
    t = [model.var(f"{name}.fraction.{j}", 0, 1)
         for j in range(len(nodes)-1)]
    model.equal({j: 1 for j in seg}, 1)
    for tj, bj in zip(t, seg):
        model.row({tj: 1, bj: -1}, upper=0)
    xrow = {x: 1}
    frow = {f: 1}
    for j, (bj, tj) in enumerate(zip(seg, t)):
        xrow[bj] = -nodes[j]
        xrow[tj] = -(nodes[j+1] - nodes[j])
        frow[bj] = -values[j]
        frow[tj] = -(values[j+1] - values[j])
    model.equal(xrow, 0)
    model.equal(frow, 0)
    return f


def interpolate(x, nodes, values):
    if x < nodes[0]-1e-7 or x > nodes[-1]+1e-7:
        raise ValueError("PWL argument outside public nodes")
    x = min(max(x, nodes[0]), nodes[-1])
    for j in range(len(nodes)-1):
        if x <= nodes[j+1]:
            return values[j] + (values[j+1]-values[j]) * (x-nodes[j]) / (nodes[j+1]-nodes[j])
    return values[-1]


def build(data, epsilon):
    model = Model()
    wells = data["wells"]
    domains = data["decision_variables"]["domains"]
    fixed = data["decision_variables"]["fixed"]
    q = {w: model.var("q."+w, *(domains[w] if w in domains else (fixed[w], fixed[w])))
         for w in wells}
    model.row({q[w]: 1 for w in wells}, upper=data["decision_variables"]["capacity_requested"])
    Q = model.var("Q")
    model.equal({Q: 1, **{q[w]: -1/20 for w in wells}}, -30)
    own3 = model.var("own.INJECT3")
    model.equal({own3: 1, q["INJECT3"]: -1/20}, -4)
    functions = data["pwl_functions"]
    own2 = pwl(model, "own2_INJECT3", own3, **{k: functions["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = pwl(model, "Q2", Q, **{k: functions["Q2"][k] for k in ("nodes", "values")})

    r = {}
    for w in wells:
        coefficients = data["layer1_deficit_models"][w]
        if not coefficients:
            r[w] = model.var("r."+w)
            model.equal({r[w]: 1, q[w]: -1}, 0)
            continue
        d = model.var("deficit."+w)
        terms = {d: 1}
        constant = coefficients.get("intercept", 0)
        if "own" in coefficients:
            terms[q[w]] = -coefficients["own"]/20
            constant -= 4*coefficients["own"]
        for key, idx in (("Q", Q), ("own2", own2), ("Q2", Q2)):
            if key in coefficients:
                terms[idx] = -coefficients[key]
        model.equal(terms, constant)
        L, U = data["deficit_bounds"][w]
        if not (L < 0 < U and U < (domains[w][0] if w in domains else fixed[w])):
            raise ValueError("Public deficit bounds insufficient to certify clipping: " + w)
        positive = model.var("positive_deficit."+w, lower=0)
        switch = model.var("positive_switch."+w, 0, 1, binary=True)
        model.row({d: 1, positive: -1}, upper=0)  # positive >= d
        model.row({positive: 1, switch: -U}, upper=0)
        model.row({positive: 1, d: -1, switch: -L}, upper=-L)
        r[w] = model.var("r."+w)
        model.equal({r[w]: 1, q[w]: -1, positive: 1}, 0)

    Z = model.var("Z")
    model.equal({Z: 1, **{r[w]: -1/20 for w in wells}}, -30)
    Z2 = pwl(model, "Z2", Z, **{k: functions["Z2"][k] for k in ("nodes", "values")})
    fopt = data["layer2"]["FOPT"]["coefficients"]
    for i, w in enumerate(wells, 1):
        model.cost[r[w]] = -fopt["r"+str(i)]/20
    model.cost[Z2] = -fopt["Z2"]
    fwit = data["layer2"]["FWIT"]["coefficients"]
    model.row({Z: fwit["Z"]}, upper=epsilon-fwit["intercept"])

    extension = data.get("experimental_extension")
    regimes = {}
    if extension:
        threshold = extension["regime_threshold"]
        for w in extension["wells"]:
            lo, hi = domains[w]
            y = model.var("regime."+w, 0, 1, binary=True)
            regimes[w] = y
            model.row({q[w]: 1, y: -(hi-threshold)}, upper=threshold)
            model.row({q[w]: 1, y: -(threshold-lo)}, lower=lo)
        model.row({q[w]: 1 for w in extension["wells"]}, upper=extension["group_capacity"])
        model.row({y: 1 for y in regimes.values()}, upper=extension["max_high_regimes"])
    return model, q, r, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        answer = {"status": "error", "epsilon_FWIT": None,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "regimes": None, "error": "epsilon must be finite"}
        Path(args.output).write_text(json.dumps(answer, indent=2) + "\n")
        return
    try:
        data = json.loads(SOURCE.read_text())
        model, q, r, regimes = build(data, args.epsilon)
        result = model.solve()
    except Exception as exc:
        answer = {"status": "error", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "regimes": None,
                  "error": str(exc)}
        Path(args.output).write_text(json.dumps(answer, indent=2) + "\n")
        return
    labels = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}
    answer = {"status": labels.get(result.status, "error"), "epsilon_FWIT": args.epsilon,
              "requested": None, "realized": None, "R": None, "FOPT": None,
              "FWIT": None, "solver_gap": None}
    if result.x is not None:
        x = result.x
        requested = {w: float(x[i]) for w, i in q.items()}
        realized = {w: float(x[i]) for w, i in r.items()}
        R = sum(realized.values())
        Z = (R-600)/20
        f = data["layer2"]["FOPT"]["coefficients"]
        Z2 = interpolate(Z, **{k: data["pwl_functions"]["Z2"][k] for k in ("nodes", "values")})
        FOPT = f["intercept"] + sum(f["r"+str(i)]*(realized[w]-80)/20
                                      for i, w in enumerate(data["wells"], 1)) + f["Z2"]*Z2
        fw = data["layer2"]["FWIT"]["coefficients"]
        answer.update(requested=requested, realized=realized, R=R, FOPT=FOPT,
                      FWIT=fw["intercept"]+fw["Z"]*Z,
                      solver_gap=float(result.mip_gap) if result.mip_gap is not None else None)
        if regimes:
            answer["regimes"] = {w: int(round(x[i])) for w, i in regimes.items()}
    elif regimes:
        answer["regimes"] = None
    Path(args.output).write_text(json.dumps(answer, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
