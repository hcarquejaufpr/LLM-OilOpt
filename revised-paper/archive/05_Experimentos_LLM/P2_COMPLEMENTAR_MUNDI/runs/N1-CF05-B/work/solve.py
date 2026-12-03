#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 problem."""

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
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lower=-math.inf, upper=math.inf, binary=False):
        idx = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lower)
        self.upper.append(1 if binary else upper)
        self.integer.append(int(binary))
        return idx

    def row(self, terms, lower=-math.inf, upper=math.inf):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.row_lower.append(lower)
        self.row_upper.append(upper)

    def eq(self, terms, rhs=0):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, spec):
        """One active segment, with its interpolation fraction in [0,1]."""
        xs, ys = spec["nodes"], spec["values"]
        y = self.var(name)
        bs = [self.var(f"{name}.segment.{j}", binary=True) for j in range(len(xs)-1)]
        ts = [self.var(f"{name}.fraction.{j}", lower=0, upper=1) for j in range(len(xs)-1)]
        self.eq({b: 1 for b in bs}, 1)
        for b, t in zip(bs, ts):
            self.row({t: 1, b: -1}, upper=0)
        self.eq({x: 1, **{b: -xs[j] for j, b in enumerate(bs)},
                 **{t: -(xs[j+1]-xs[j]) for j, t in enumerate(ts)}})
        self.eq({y: 1, **{b: -ys[j] for j, b in enumerate(bs)},
                 **{t: -(ys[j+1]-ys[j]) for j, t in enumerate(ts)}})
        return y

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for i, terms in enumerate(self.rows):
            for j, value in terms.items():
                rr.append(i); cc.append(j); vv.append(value)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        cost = np.zeros(len(self.names))
        cost[objective] = -1
        result = milp(cost, integrality=np.asarray(self.integer),
                      bounds=Bounds(self.lower, self.upper),
                      constraints=LinearConstraint(matrix, self.row_lower, self.row_upper),
                      options={"mip_rel_gap": 1e-8, "time_limit": 100})
        return result


def build(public, epsilon):
    m = Model()
    wells = public["wells"]
    domains = public["decision_variables"]["domains"]
    fixed = public["decision_variables"]["fixed"]
    q = {w: m.var(f"q.{w}", *(domains[w] if w in domains else (fixed[w], fixed[w]))) for w in wells}
    m.row({v: 1 for v in q.values()}, upper=public["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    pwl_own = m.pwl("PWL.own2_INJECT3", own3, public["pwl_functions"]["own2_INJECT3"])
    pwl_Q = m.pwl("PWL.Q2", Q, public["pwl_functions"]["Q2"])

    r = {}
    for w in wells:
        d = m.var(f"deficit.{w}")
        c = m.var(f"clipped.{w}", lower=0)
        r[w] = m.var(f"r.{w}")
        coeff = public["layer1_deficit_models"][w]
        expression = {d: 1}
        if "own" in coeff:
            expression[q[w]] = -coeff["own"] / 20
        if "Q" in coeff:
            expression[Q] = -coeff["Q"]
        if w == "INJECT3":
            expression[pwl_own] = -coeff["own2"]
            expression[pwl_Q] = -coeff["Q2"]
        m.eq(expression, coeff.get("intercept", 0) - coeff.get("own", 0)*4)
        # Public interval bounds validate the disjunction constants only. The
        # tiny outward margin absorbs decimal rounding in those bounds.
        lo, hi = public["deficit_bounds"][w]
        if not coeff:
            m.eq({c: 1, d: -1})
        elif lo < 0 < hi:
            lo -= 1e-7
            hi += 1e-7
            active = m.var(f"positive_deficit.{w}", binary=True)
            m.row({c: 1, d: -1}, lower=0)
            m.row({c: 1, d: -1, active: -lo}, upper=-lo)
            m.row({c: 1, active: -hi}, upper=0)
        else:
            m.eq({c: 1, d: -1} if lo >= 0 else {c: 1})
        # Every valid deficit is below its well's minimum requested injection,
        # hence clip(d,0,q) = max(d,0) over the public feasible set.
        m.eq({r[w]: 1, q[w]: -1, c: 1})

    R = m.var("R")
    m.eq({R: 1, **{v: -1 for v in r.values()}})
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    pwl_Z = m.pwl("PWL.Z2", Z, public["pwl_functions"]["Z2"])
    fc = public["layer2"]["FOPT"]["coefficients"]
    F = m.var("FOPT")
    frow = {F: 1, pwl_Z: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        frow[r[w]] = -fc[f"r{i}"]/20
    m.eq(frow, fc["intercept"] - 4*sum(fc[f"r{i}"] for i in range(1, len(wells)+1)))
    wc = public["layer2"]["FWIT"]["coefficients"]
    FW = m.var("FWIT")
    m.eq({FW: 1, Z: -wc["Z"]}, wc["intercept"])
    m.row({FW: 1}, upper=epsilon)

    regimes = {}
    if "experimental_extension" in public:
        e = public["experimental_extension"]
        for w in e["wells"]:
            y = m.var(f"regime.{w}", binary=True)
            regimes[w] = y
            low, high = domains[w]
            threshold = e["regime_threshold"]
            m.row({q[w]: 1, y: -(high-threshold)}, upper=threshold)
            m.row({q[w]: 1, y: -(threshold-low)}, lower=low)
        m.row({v: 1 for v in regimes.values()}, upper=e["max_high_regimes"])
        m.row({q[w]: 1 for w in e["wells"]}, upper=e["group_capacity"])
    return m, q, r, R, F, FW, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    public = json.loads(DATA.read_text())
    model, q, r, R, F, FW, regimes = build(public, args.epsilon)
    result = model.solve(F)
    if result.x is None:
        raise RuntimeError(f"MILP has no solution: {result.message}")
    x = result.x
    output = {"status": "optimal" if result.status == 0 else "limit_reached",
              "epsilon_FWIT": args.epsilon,
              "requested": {w: float(x[i]) for w, i in q.items()},
              "realized": {w: float(x[i]) for w, i in r.items()},
              "R": float(x[R]), "FOPT": float(x[F]), "FWIT": float(x[FW]),
              "solver_gap": float(result.mip_gap)}
    if regimes:
        output["regimes"] = {w: int(round(x[i])) for w, i in regimes.items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
