#!/usr/bin/env python3
"""Exact mixed-integer linear model of the public P2 problem."""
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
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def eq(self, terms, rhs=0):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, y, function):
        """Disaggregated segment formulation: one active segment, exact graph."""
        xs, ys = function["nodes"], function["values"]
        segments = []
        for j in range(len(xs) - 1):
            b = self.var(f"{name}.segment.{j}", binary=True)
            t = self.var(f"{name}.position.{j}", lo=0, hi=1)
            self.row({t: 1, b: -1}, hi=0)
            segments.append((b, t))
        self.eq({b: 1 for b, _ in segments}, 1)
        xrow, yrow = {x: 1}, {y: 1}
        for j, (b, t) in enumerate(segments):
            xrow[b] = -xs[j]
            xrow[t] = -(xs[j + 1] - xs[j])
            yrow[b] = -ys[j]
            yrow[t] = -(ys[j + 1] - ys[j])
        self.eq(xrow)
        self.eq(yrow)

    def solve(self, objective):
        ri, ci, data = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                ri.append(i)
                ci.append(j)
                data.append(value)
        matrix = coo_array((np.array(data, dtype=float),
                            (np.array(ri, dtype=np.int32), np.array(ci, dtype=np.int32))),
                           shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1 / 10000
        return milp(c, integrality=np.array(self.integer, dtype=np.int32),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix, self.row_lower, self.row_upper),
                    options={"mip_rel_gap": 1e-9})


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    domains = p["decision_variables"]["domains"]
    fixed = p["decision_variables"]["fixed"]
    q, r = {}, {}
    for w in wells:
        lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
        q[w] = m.var(f"q.{w}", lo, hi)
        r[w] = m.var(f"r.{w}")
    m.row({q[w]: 1 for w in wells}, hi=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    pwl = p["pwl_functions"]
    own2 = m.var("pwl.own2_INJECT3")
    Q2 = m.var("pwl.Q2")
    m.pwl("own2_INJECT3", own3, own2, pwl["own2_INJECT3"])
    m.pwl("Q2", Q, Q2, pwl["Q2"])
    for w in wells:
        coeff = p["layer1_deficit_models"][w]
        if not coeff:
            m.eq({r[w]: 1, q[w]: -1})
            continue
        d = m.var(f"deficit.{w}")
        # d = intercept + own*(q-80)/20 + Q*Q + two public PWL terms.
        row = {d: 1, q[w]: -coeff.get("own", 0) / 20,
               Q: -coeff.get("Q", 0)}
        if w == "INJECT3":
            row[own2] = -coeff["own2"]
            row[Q2] = -coeff["Q2"]
        m.eq(row, coeff.get("intercept", 0) - 4 * coeff.get("own", 0))
        c = m.var(f"clip.{w}")
        b = m.var(f"positive_deficit.{w}", binary=True)
        L, U = p["deficit_bounds"][w]
        # Valid Big-M values. The supplied bounds are not imposed on d.
        m.row({c: 1, d: -1}, lo=0)
        m.row({c: 1}, lo=0)
        m.row({c: 1, b: -U}, hi=0)
        m.row({c: 1, d: -1, b: -L}, hi=-L)
        m.eq({r[w]: 1, q[w]: -1, c: 1})
    ext = p.get("experimental_extension")
    regimes = {}
    if ext:
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            y = m.var(f"regime.{w}", binary=True)
            regimes[w] = y
            lo, hi = domains[w]
            # q <= T + (hi-T)y; q >= lo + (T-lo)y.
            m.row({q[w]: 1, y: -(hi - threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold - lo)}, lo=lo)
        m.row({regimes[w]: 1 for w in ext["wells"]}, hi=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    R = m.var("R")
    Z = m.var("Z")
    Z2 = m.var("pwl.Z2")
    m.eq({R: 1, **{r[w]: -1 for w in wells}})
    m.eq({Z: 20, R: -1}, -600)
    m.pwl("Z2", Z, Z2, pwl["Z2"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    frow = {FOPT: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        frow[r[w]] = -fc[f"r{i}"] / 20
    m.eq(frow, fc["intercept"] - 4 * sum(fc[f"r{i}"] for i in range(1, 9)))
    fw = p["layer2"]["FWIT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.eq({FWIT: 1, Z: -fw["Z"]}, fw["intercept"])
    m.row({FWIT: 1}, hi=epsilon)
    return m, dict(q=q, r=r, R=R, FOPT=FOPT, FWIT=FWIT, regimes=regimes)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    model, ix = build(p, args.epsilon)
    result = model.solve(ix["FOPT"])
    output = {"status": "optimal" if result.status == 0 else
              "limit" if result.status == 1 else
              "infeasible" if result.status == 2 else "solver_error",
              "epsilon_FWIT": args.epsilon}
    if result.x is not None:
        x = result.x
        output.update(requested={w: float(x[k]) for w, k in ix["q"].items()},
                      realized={w: float(x[k]) for w, k in ix["r"].items()},
                      R=float(x[ix["R"]]), FOPT=float(x[ix["FOPT"]]),
                      FWIT=float(x[ix["FWIT"]]),
                      solver_gap=float(result.mip_gap))
        if ix["regimes"]:
            output["regimes"] = {w: int(round(x[k])) for w, k in ix["regimes"].items()}
    else:
        output.update(requested=None, realized=None, R=None, FOPT=None,
                      FWIT=None, solver_gap=None)
        if ix["regimes"]:
            output["regimes"] = None
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
