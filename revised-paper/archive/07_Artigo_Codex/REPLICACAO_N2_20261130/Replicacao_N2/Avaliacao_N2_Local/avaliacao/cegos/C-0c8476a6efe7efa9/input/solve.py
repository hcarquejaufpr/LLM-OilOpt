#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 graph and its experimental extension."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class MILP:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.lower, self.upper = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        index = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lo)
        self.ub.append(1.0 if binary else hi)
        self.integrality.append(1 if binary else 0)
        return index

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append(terms)
        self.lower.append(lo)
        self.upper.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def le(self, terms, rhs):
        self.row(terms, hi=rhs)

    def ge(self, terms, rhs):
        self.row(terms, lo=rhs)

    def pwl(self, name, x, function):
        """Disaggregated adjacent-node convex combination: exact graph, not epigraph."""
        xs, ys = function["nodes"], function["values"]
        assert len(xs) == len(ys) and len(xs) >= 2
        assert all(a < b for a, b in zip(xs, xs[1:]))
        lam = [self.var(f"{name}.lambda.{k}", 0, 1) for k in range(len(xs))]
        seg = [self.var(f"{name}.segment.{j}", binary=True) for j in range(len(xs)-1)]
        y = self.var(name)
        self.eq({k: 1 for k in lam}, 1)
        self.eq({k: 1 for k in seg}, 1)
        self.eq({x: 1, **{k: -v for k, v in zip(lam, xs)}}, 0)
        self.eq({y: 1, **{k: -v for k, v in zip(lam, ys)}}, 0)
        for k, lk in enumerate(lam):
            terms = {lk: 1}
            if k > 0:
                terms[seg[k-1]] = -1
            if k < len(seg):
                terms[seg[k]] = -1
            self.le(terms, 0)
        return y

    def solve(self, objective):
        rows, cols, data = [], [], []
        for i, terms in enumerate(self.rows):
            for j, value in terms.items():
                if value:
                    rows.append(i)
                    cols.append(j)
                    data.append(value)
        matrix = coo_matrix((data, (rows, cols)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1
        return milp(c, integrality=np.array(self.integrality),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(matrix, self.lower, self.upper),
                    options={"mip_rel_gap": 1e-9})


def interpolate(x, function):
    xs, ys = function["nodes"], function["values"]
    if not xs[0]-1e-6 <= x <= xs[-1]+1e-6:
        raise ArithmeticError("PWL argument outside public nodes")
    if x <= xs[0]:
        return ys[0]
    for k in range(len(xs)-1):
        if x <= xs[k+1]:
            return ys[k] + (ys[k+1]-ys[k])*(x-xs[k])/(xs[k+1]-xs[k])
    return ys[-1]


def evaluate(p, q):
    wells = p["wells"]
    pwl = p["pwl_functions"]
    Q = (sum(q.values())-600)/20
    r = {}
    for w in wells:
        m = p["layer1_deficit_models"][w]
        own = (q[w]-80)/20
        d = m.get("intercept", 0) + m.get("own", 0)*own + m.get("Q", 0)*Q
        if w == "INJECT3":
            d += m["own2"]*interpolate(own, pwl["own2_INJECT3"])
            d += m["Q2"]*interpolate(Q, pwl["Q2"])
        r[w] = q[w] - min(max(d, 0), q[w])
    R = sum(r.values())
    Z = (R-600)/20
    fc = p["layer2"]["FOPT"]["coefficients"]
    fopt = fc["intercept"] + sum(fc[f"r{i}"]*(r[w]-80)/20 for i, w in enumerate(wells, 1))
    fopt += fc["Z2"]*interpolate(Z, pwl["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    fwit = fw["intercept"] + fw["Z"]*Z
    return r, R, fopt, fwit


def build(p, epsilon):
    m = MILP()
    wells = p["wells"]
    dv = p["decision_variables"]
    q = {}
    for w in wells:
        if w in dv["fixed"]:
            v = dv["fixed"][w]
            q[w] = m.var("q."+w, v, v)
        else:
            lo, hi = dv["domains"][w]
            q[w] = m.var("q."+w, lo, hi)
    m.le({v: 1 for v in q.values()}, dv["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    own2_3 = m.pwl("own2.INJECT3", own3, p["pwl_functions"]["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, p["pwl_functions"]["Q2"])

    r = {}
    for w in wells:
        dm = p["layer1_deficit_models"][w]
        d = m.var("deficit."+w)
        terms = {d: 1}
        constant = dm.get("intercept", 0)
        if "own" in dm:
            terms[q[w]] = -dm["own"]/20
            constant -= dm["own"]*80/20
        if "Q" in dm:
            terms[Q] = -dm["Q"]
        if w == "INJECT3":
            terms[own2_3] = -dm["own2"]
            terms[Q2] = -dm["Q2"]
        m.eq(terms, constant)

        # These auxiliary limits determine valid M values; no bound is placed on d or r.
        low, high = p["deficit_bounds"][w]
        margin = 1e-6
        low -= margin
        high += margin
        u = m.var("positive_deficit."+w)
        positive = m.var("deficit_positive."+w, binary=True)
        m.ge({u: 1, d: -1}, 0)
        m.ge({u: 1}, 0)
        m.le({u: 1, d: -1, positive: -low}, -low)
        m.le({u: 1, positive: -max(high, 0)}, 0)

        clipped = m.var("clipped."+w)
        use_u = m.var("clip_uses_deficit."+w, binary=True)
        qlo = dv["fixed"].get(w, dv["domains"].get(w, [None])[0])
        qhi = dv["fixed"].get(w, dv["domains"].get(w, [None, None])[1])
        M_u_minus_q = max(0, high-qlo)
        M_q_minus_u = qhi
        m.le({clipped: 1, u: -1}, 0)
        m.le({clipped: 1, q[w]: -1}, 0)
        m.ge({clipped: 1, u: -1, use_u: -M_u_minus_q}, -M_u_minus_q)
        m.ge({clipped: 1, q[w]: -1, use_u: M_q_minus_u}, 0)
        r[w] = m.var("r."+w)
        m.eq({r[w]: 1, q[w]: -1, clipped: 1}, 0)

    R = m.var("R")
    m.eq({R: 1, **{v: -1 for v in r.values()}}, 0)
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, p["pwl_functions"]["Z2"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    fopt = m.var("FOPT")
    terms = {fopt: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        terms[r[w]] = -fc[f"r{i}"]/20
    m.eq(terms, fc["intercept"]-sum(fc[f"r{i}"]*80/20 for i in range(1, len(wells)+1)))
    fw = p["layer2"]["FWIT"]["coefficients"]
    fwit = m.var("FWIT")
    m.eq({fwit: 1, Z: -fw["Z"]}, fw["intercept"])
    m.le({fwit: 1}, epsilon)

    regimes = {}
    if "experimental_extension" in p:
        ext = p["experimental_extension"]
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            lo, hi = dv["domains"][w]
            y = m.var("regime."+w, binary=True)
            regimes[w] = y
            m.le({q[w]: 1, y: -(hi-threshold)}, threshold)
            m.ge({q[w]: 1, y: -(threshold-lo)}, lo)
        m.le({v: 1 for v in regimes.values()}, ext["max_high_regimes"])
        m.le({q[w]: 1 for w in ext["wells"]}, ext["group_capacity"])
    return m, q, r, R, fopt, fwit, regimes


def run(epsilon):
    p = json.loads(PUBLIC.read_text())
    m, qv, rv, Rv, fv, wv, yv = build(p, epsilon)
    result = m.solve(fv)
    if result.status != 0 or result.x is None:
        raise RuntimeError(f"MILP failed: status={result.status}; {result.message}")
    x = result.x
    q = {w: float(x[v]) for w, v in qv.items()}
    r, R, fopt, fwit = evaluate(p, q)
    if (max(abs(r[w]-x[rv[w]]) for w in q) > 1e-3 or
            abs(R-x[Rv]) > 1e-3 or abs(fopt-x[fv]) > 1e-2 or
            abs(fwit-x[wv]) > 1e-2 or fwit > epsilon+1e-3):
        raise ArithmeticError("solver solution differs from public functions or epsilon")
    output = {"status": "optimal", "epsilon_FWIT": epsilon,
              "requested": q, "realized": r, "R": R, "FOPT": fopt,
              "FWIT": fwit, "solver_gap": float(result.mip_gap)}
    if yv:
        output["regimes"] = {w: int(round(x[v])) for w, v in yv.items()}
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    args.output.write_text(json.dumps(run(args.epsilon), indent=2, ensure_ascii=False)+"\n")


if __name__ == "__main__":
    main()
