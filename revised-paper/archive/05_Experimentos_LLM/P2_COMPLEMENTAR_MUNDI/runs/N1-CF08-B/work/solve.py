#!/usr/bin/env python3
"""Exact MILP for the public P2 instance. Requires scipy with HiGHS MILP."""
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
        self.rows, self.cols, self.data = [], [], []
        self.row_lower, self.row_upper = [], []

    def var(self, name, lower=-np.inf, upper=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lower)
        self.upper.append(1.0 if binary else upper)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, terms, lower=-np.inf, upper=np.inf):
        k = len(self.row_lower)
        self.row_lower.append(lower)
        self.row_upper.append(upper)
        for j, value in terms.items():
            if value:
                self.rows.append(k)
                self.cols.append(j)
                self.data.append(value)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def solve(self, objective):
        n = len(self.names)
        a = coo_matrix((self.data, (self.rows, self.cols)),
                       shape=(len(self.row_lower), n)).tocsr()
        c = np.zeros(n)
        c[objective] = -1.0 / 100000.0
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(a, self.row_lower, self.row_upper),
                    options={"mip_rel_gap": 1e-9, "time_limit": 100.0})


def pwl(model, name, x, table):
    """Disjunctive graph: exactly one segment and its local coordinate."""
    xs, ys = table["nodes"], table["values"]
    if len(xs) != len(ys) or len(xs) < 2 or any(b <= a for a, b in zip(xs, xs[1:])):
        raise ValueError(f"Invalid PWL table: {name}")
    y = model.var(name)
    b = [model.var(f"{name}_segment_{j}", binary=True) for j in range(len(xs)-1)]
    t = [model.var(f"{name}_fraction_{j}", lower=0) for j in range(len(xs)-1)]
    model.eq({v: 1 for v in b}, 1)
    for bj, tj in zip(b, t):
        model.row({tj: 1, bj: -1}, upper=0)
    xt = {x: 1}
    yt = {y: 1}
    for j, (bj, tj) in enumerate(zip(b, t)):
        xt[bj] = -xs[j]
        xt[tj] = -(xs[j+1]-xs[j])
        yt[bj] = -ys[j]
        yt[tj] = -(ys[j+1]-ys[j])
    model.eq(xt, 0)
    model.eq(yt, 0)
    return y


def interp(x, table):
    xs, ys = table["nodes"], table["values"]
    if x < xs[0]-1e-5 or x > xs[-1]+1e-5:
        raise ValueError(f"PWL argument outside public nodes: {x}")
    for j in range(len(xs)-1):
        if x <= xs[j+1]+1e-12:
            return ys[j]+(ys[j+1]-ys[j])*(x-xs[j])/(xs[j+1]-xs[j])
    return ys[-1]


def evaluate(public, q):
    wells = public["wells"]
    tables = public["pwl_functions"]
    Q = (sum(q.values())-600)/20
    r = {}
    for w in wells:
        spec = public["layer1_deficit_models"][w]
        own = (q[w]-80)/20
        d = spec.get("intercept", 0)+spec.get("own", 0)*own+spec.get("Q", 0)*Q
        if w == "INJECT3":
            d += spec["own2"]*interp(own, tables["own2_INJECT3"])
            d += spec["Q2"]*interp(Q, tables["Q2"])
        r[w] = q[w]-min(max(d, 0), q[w])
    R = sum(r.values())
    Z = (R-600)/20
    fc = public["layer2"]["FOPT"]["coefficients"]
    fopt = fc["intercept"] + sum(fc[f"r{i}"]*(r[w]-80)/20
                                  for i, w in enumerate(wells, 1))
    fopt += fc["Z2"]*interp(Z, tables["Z2"])
    fw = public["layer2"]["FWIT"]["coefficients"]
    fwit = fw["intercept"]+fw["Z"]*Z
    return r, R, fopt, fwit


def optimize(public, epsilon):
    m = Model()
    wells = public["wells"]
    decision = public["decision_variables"]
    q = {}
    for w in wells:
        if w in decision["fixed"]:
            v = decision["fixed"][w]
            q[w] = m.var(f"q_{w}", v, v)
        else:
            lo, hi = decision["domains"][w]
            q[w] = m.var(f"q_{w}", lo, hi)
    m.row({v: 1 for v in q.values()}, upper=decision["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var("own_INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    tables = public["pwl_functions"]
    own2 = pwl(m, "own2_INJECT3", own3, tables["own2_INJECT3"])
    Q2 = pwl(m, "Q2", Q, tables["Q2"])
    r = {}
    for w in wells:
        spec = public["layer1_deficit_models"][w]
        d = m.var(f"deficit_{w}")
        equation = {d: 1, Q: -spec.get("Q", 0), q[w]: -spec.get("own", 0)/20}
        if w == "INJECT3":
            equation[own2] = -spec["own2"]
            equation[Q2] = -spec["Q2"]
        m.eq(equation, spec.get("intercept", 0)-4*spec.get("own", 0))
        lo, hi = public["deficit_bounds"][w]
        q_min = decision["fixed"].get(w, decision["domains"].get(w, [None])[0])
        if hi >= q_min:
            raise ValueError(f"Upper clipping may be active for {w}")
        # Bounds choose valid M values; they are never imposed on deficit.
        clip = m.var(f"clip_{w}", lower=0)
        active = m.var(f"positive_deficit_{w}", binary=True)
        margin = 1e-7
        m.row({clip: 1, d: -1}, lower=0)
        m.row({clip: 1, active: -(hi+margin)}, upper=0)
        m.row({clip: 1, d: -1, active: -(lo-margin)}, upper=-(lo-margin))
        r[w] = m.var(f"r_{w}")
        m.eq({r[w]: 1, q[w]: -1, clip: 1}, 0)
    R = m.var("R")
    m.eq({R: 1, **{v: -1 for v in r.values()}}, 0)
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = pwl(m, "Z2", Z, tables["Z2"])
    fc = public["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    equation = {FOPT: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        equation[r[w]] = -fc[f"r{i}"]/20
    m.eq(equation, fc["intercept"]-4*sum(fc[f"r{i}"] for i in range(1, 9)))
    fw = public["layer2"]["FWIT"]["coefficients"]
    m.row({Z: fw["Z"]}, upper=epsilon-fw["intercept"])
    extension = public.get("experimental_extension")
    regimes = {}
    if extension:
        # Optional public extension, when present in the input specification.
        for w in extension["wells"]:
            y = m.var(f"regime_{w}", binary=True)
            regimes[w] = y
            threshold = extension["regime_threshold"]
            lo, hi = decision["domains"][w]
            m.row({q[w]: 1, y: -(hi-threshold)}, upper=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lower=lo)
        m.row({v: 1 for v in regimes.values()}, upper=extension["max_high_regimes"])
        m.row({q[w]: 1 for w in extension["wells"]}, upper=extension["group_capacity"])
    result = m.solve(FOPT)
    if result.x is None:
        return {"status": "infeasible" if result.status == 2 else "solver_error",
                "epsilon_FWIT": epsilon, "requested": {}, "realized": {},
                "R": None, "FOPT": None, "FWIT": None, "solver_gap": None,
                "message": result.message}
    requested = {w: float(result.x[q[w]]) for w in wells}
    realized, total, fopt, fwit = evaluate(public, requested)
    output = {"status": "optimal" if result.status == 0 else "limit_reached",
              "epsilon_FWIT": epsilon, "requested": requested, "realized": realized,
              "R": total, "FOPT": fopt, "FWIT": fwit,
              "solver_gap": float(getattr(result, "mip_gap", math.nan))}
    if extension:
        output["regimes"] = {w: int(round(result.x[v])) for w, v in regimes.items()}
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    public = json.loads(PUBLIC.read_text())
    output = optimize(public, args.epsilon)
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
