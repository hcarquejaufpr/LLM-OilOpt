#!/usr/bin/env python3
"""Exact mixed-integer linear representation of the public P2 problem."""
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
        self.rows, self.lhs, self.rhs = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(int(binary))
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({i: v for i, v in terms.items() if v})
        self.lhs.append(lo)
        self.rhs.append(hi)

    def equal(self, terms, value):
        self.row(terms, value, value)

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for j, row in enumerate(self.rows):
            for i, value in row.items():
                rr.append(j)
                cc.append(i)
                vv.append(value)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1
        result = milp(c, integrality=np.array(self.integer),
                      bounds=Bounds(self.lower, self.upper),
                      constraints=LinearConstraint(a, self.lhs, self.rhs),
                      options={"mip_rel_gap": 1e-9})
        return result


def pwl(m, name, argument, data):
    """Full graph of a continuous PWL function, using adjacent lambdas."""
    xs, ys = data["nodes"], data["values"]
    if len(xs) != len(ys) or len(xs) < 2 or any(a >= b for a, b in zip(xs, xs[1:])):
        raise ValueError(f"Invalid PWL nodes: {name}")
    lam = [m.var(f"{name}.lambda.{j}", 0, 1) for j in range(len(xs))]
    seg = [m.var(f"{name}.segment.{j}", binary=True) for j in range(len(xs)-1)]
    value = m.var(f"{name}.value")
    m.equal({i: 1 for i in lam}, 1)
    m.equal({i: 1 for i in seg}, 1)
    m.equal({argument: 1, **{i: -x for i, x in zip(lam, xs)}}, 0)
    m.equal({value: 1, **{i: -y for i, y in zip(lam, ys)}}, 0)
    for j, li in enumerate(lam):
        adjacent = [seg[k] for k in (j-1, j) if 0 <= k < len(seg)]
        m.row({li: 1, **{s: -1 for s in adjacent}}, hi=0)
    return value


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    q, r, d, clip = {}, {}, {}, {}
    for w in wells:
        if w in p["decision_variables"]["fixed"]:
            v = p["decision_variables"]["fixed"][w]
            q[w] = m.var(f"q.{w}", v, v)
        else:
            lo, hi = p["decision_variables"]["domains"][w]
            q[w] = m.var(f"q.{w}", lo, hi)
        r[w] = m.var(f"r.{w}")
    m.row({q[w]: 1 for w in wells}, hi=p["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    m.equal({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own.INJECT3")
    m.equal({own3: 20, q["INJECT3"]: -1}, -80)
    own2 = pwl(m, "own2_INJECT3", own3, p["pwl_functions"]["own2_INJECT3"])
    Q2 = pwl(m, "Q2", Q, p["pwl_functions"]["Q2"])

    for w in wells:
        coeff = p["layer1_deficit_models"][w]
        d[w] = m.var(f"deficit.{w}")
        terms = {d[w]: 1, q[w]: -coeff.get("own", 0)/20,
                 Q: -coeff.get("Q", 0)}
        constant = coeff.get("intercept", 0) - 4*coeff.get("own", 0)
        if w == "INJECT3":
            terms[own2] = -coeff["own2"]
            terms[Q2] = -coeff["Q2"]
        m.equal(terms, constant)

        # The supplied valid deficit bound U is below the well's minimum q.
        # Thus clip(d, 0, q) = max(d, 0) throughout the public domain.
        L, U = p["deficit_bounds"][w]
        qmin = p["decision_variables"]["fixed"].get(w)
        if qmin is None:
            qmin = p["decision_variables"]["domains"][w][0]
        if not U < qmin:
            raise ValueError(f"Clipping reduction not valid for {w}")
        clip[w] = m.var(f"clip.{w}")
        positive = m.var(f"positive.{w}", binary=True)
        m.row({clip[w]: 1}, lo=0)
        m.row({clip[w]: 1, d[w]: -1}, lo=0)
        m.row({clip[w]: 1, positive: -max(U, 0)}, hi=0)
        m.row({clip[w]: 1, d[w]: -1, positive: -L}, hi=-L)
        m.equal({r[w]: 1, q[w]: -1, clip[w]: 1}, 0)

    regimes = {}
    if "experimental_extension" in p:
        ext = p["experimental_extension"]
        group = ext["wells"]
        t = ext["regime_threshold"]
        for w in group:
            lo, hi = p["decision_variables"]["domains"][w]
            y = m.var(f"regime.{w}", binary=True)
            regimes[w] = y
            # q <= t + (hi-t)y ; q >= lo + (t-lo)y.
            m.row({q[w]: 1, y: -(hi-t)}, hi=t)
            m.row({q[w]: -1, y: t-lo}, hi=-lo)
        m.row({regimes[w]: 1 for w in group}, hi=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in group}, hi=ext["group_capacity"])

    R = m.var("R")
    m.equal({R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = m.var("Z")
    m.equal({Z: 20, R: -1}, -600)
    Z2 = pwl(m, "Z2", Z, p["pwl_functions"]["Z2"])
    FOPT = m.var("FOPT")
    fc = p["layer2"]["FOPT"]["coefficients"]
    m.equal({FOPT: 1, Z2: -fc["Z2"],
             **{r[w]: -fc[f"r{i}"]/20 for i, w in enumerate(wells, 1)}},
            fc["intercept"] - 4*sum(fc[f"r{i}"] for i in range(1, len(wells)+1)))
    FWIT = m.var("FWIT")
    fw = p["layer2"]["FWIT"]["coefficients"]
    m.equal({FWIT: 1, Z: -fw["Z"]}, fw["intercept"])
    m.row({FWIT: 1}, hi=epsilon)
    return m, (q, r, R, FOPT, FWIT, regimes)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    model, (q, r, R, FOPT, FWIT, regimes) = build(p, args.epsilon)
    result = model.solve(FOPT)
    if result.x is None or result.status != 0:
        payload = {"status": "error", "epsilon_FWIT": args.epsilon,
                   "requested": None, "realized": None, "R": None,
                   "FOPT": None, "FWIT": None, "solver_gap": None,
                   "message": str(result.message)}
        if regimes:
            payload["regimes"] = None
        args.output.write_text(json.dumps(payload, indent=2) + "\n")
        raise RuntimeError(result.message)
    x = result.x
    payload = {"status": "optimal", "epsilon_FWIT": args.epsilon,
               "requested": {w: float(x[i]) for w, i in q.items()},
               "realized": {w: float(x[i]) for w, i in r.items()},
               "R": float(x[R]), "FOPT": float(x[FOPT]),
               "FWIT": float(x[FWIT]), "solver_gap": float(result.mip_gap)}
    if regimes:
        payload["regimes"] = {w: int(round(x[i])) for w, i in regimes.items()}
    args.output.write_text(json.dumps(payload, indent=2) + "\n")


if __name__ == "__main__":
    main()
