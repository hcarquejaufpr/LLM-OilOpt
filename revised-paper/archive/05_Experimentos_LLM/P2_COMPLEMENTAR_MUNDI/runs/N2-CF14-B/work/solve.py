#!/usr/bin/env python3
"""Exact disjunctive MILP for the public P2 problem."""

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

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({k: float(v) for k, v in terms.items() if v})
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def equal(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, label, x, spec):
        """Union of closed line segments, with exactly one active segment."""
        xs, vs = spec["nodes"], spec["values"]
        v = self.var("pwl_" + label)
        ys = [self.var(f"segment_{label}_{j}", binary=True) for j in range(len(xs)-1)]
        ts = [self.var(f"fraction_{label}_{j}", 0, 1) for j in range(len(xs)-1)]
        self.equal({y: 1 for y in ys}, 1)
        for t, y in zip(ts, ys):
            self.row({t: 1, y: -1}, hi=0)
        xrow, vrow = {x: 1}, {v: 1}
        for j, (y, t) in enumerate(zip(ys, ts)):
            xrow[y] = -xs[j]
            xrow[t] = -(xs[j+1] - xs[j])
            vrow[y] = -vs[j]
            vrow[t] = -(vs[j+1] - vs[j])
        self.equal(xrow, 0)
        self.equal(vrow, 0)
        return v

    def matrices(self):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for k, val in row.items():
                rr.append(i)
                cc.append(k)
                vv.append(val)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return Bounds(self.lower, self.upper), LinearConstraint(a, self.row_lower, self.row_upper)


def interpolate(x, spec):
    xs, vs = spec["nodes"], spec["values"]
    if x < xs[0] - 1e-6 or x > xs[-1] + 1e-6:
        raise ValueError("PWL argument outside public nodes")
    if x <= xs[0]:
        return vs[0]
    if x >= xs[-1]:
        return vs[-1]
    for j in range(len(xs)-1):
        if x <= xs[j+1]:
            return vs[j] + (vs[j+1]-vs[j]) * (x-xs[j]) / (xs[j+1]-xs[j])
    raise AssertionError("unreachable")


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    dv = p["decision_variables"]
    q = {}
    for w in wells:
        lo, hi = (dv["fixed"][w],)*2 if w in dv["fixed"] else dv["domains"][w]
        q[w] = m.var("q_" + w, lo, hi)
    m.row({q[w]: 1 for w in wells}, hi=dv["capacity_requested"])
    Q = m.var("Q")
    m.equal({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own_INJECT3")
    m.equal({own3: 20, q["INJECT3"]: -1}, -80)
    pwl = p["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", own3, pwl["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, pwl["Q2"])

    r = {}
    for w in wells:
        coeff = p["layer1_deficit_models"][w]
        d = m.var("deficit_" + w)
        # d = intercept + own*(q-80)/20 + Q*Q + own2*PWL + Q2*PWL.
        terms = {d: 1, Q: -coeff.get("Q", 0)}
        if coeff.get("own", 0):
            terms[q[w]] = -coeff["own"] / 20
        if w == "INJECT3":
            terms[own2] = -coeff["own2"]
            terms[Q2] = -coeff["Q2"]
        rhs = coeff.get("intercept", 0) - 4 * coeff.get("own", 0)
        m.equal(terms, rhs)

        r[w] = m.var("r_" + w)
        if not coeff:
            m.equal({d: 1}, 0)
            m.equal({r[w]: 1, q[w]: -1}, 0)
            continue
        # Public auxiliary bounds are valid globally; a small outward pad
        # avoids rounding at printed endpoints. U < min(q), so clip(d,0,q)=max(d,0).
        L, U = p["deficit_bounds"][w]
        L -= 1e-7
        U += 1e-7
        qmin = dv["fixed"].get(w, dv["domains"].get(w, [None])[0])
        if U >= qmin:
            raise ValueError("Upper clipping branch cannot be eliminated")
        c = m.var("positive_deficit_" + w)
        y = m.var("positive_branch_" + w, binary=True)
        m.row({c: 1, d: -1}, lo=0)
        m.row({c: 1}, lo=0)
        m.row({c: 1, d: -1, y: -L}, hi=-L)
        m.row({c: 1, y: -U}, hi=0)
        m.equal({r[w]: 1, q[w]: -1, c: 1}, 0)

    R = m.var("R")
    m.equal({R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = m.var("Z")
    m.equal({Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, pwl["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    m.row({Z: fw["Z"]}, hi=epsilon-fw["intercept"])

    extension = p.get("experimental_extension")
    regimes = {}
    if extension:
        threshold = extension["regime_threshold"]
        for w in extension["wells"]:
            lo, hi = dv["domains"][w]
            y = m.var("high_regime_" + w, binary=True)
            regimes[w] = y
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({v: 1 for v in regimes.values()}, hi=extension["max_high_regimes"])
        m.row({q[w]: 1 for w in extension["wells"]}, hi=extension["group_capacity"])

    c = np.zeros(len(m.names))
    fc = p["layer2"]["FOPT"]["coefficients"]
    for i, w in enumerate(wells, 1):
        c[r[w]] = -fc[f"r{i}"] / 20 / 1000
    c[Z2] = -fc["Z2"] / 1000
    return m, c, q, r, regimes


def evaluate(p, q, r):
    R = sum(r.values())
    Z = (R-600)/20
    fc = p["layer2"]["FOPT"]["coefficients"]
    fopt = fc["intercept"] + sum(fc[f"r{i}"]*(r[w]-80)/20 for i, w in enumerate(p["wells"], 1))
    fopt += fc["Z2"]*interpolate(Z, p["pwl_functions"]["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    return R, fopt, fw["intercept"]+fw["Z"]*Z


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epsilon", type=float, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error("epsilon must be finite")
    p = json.loads(DATA.read_text())
    m, c, qi, ri, yi = build(p, args.epsilon)
    bounds, linear = m.matrices()
    result = milp(c, integrality=m.integer, bounds=bounds, constraints=linear,
                  options={"mip_rel_gap": 1e-9})
    out = {"status": "optimal" if result.status == 0 else ("infeasible" if result.status == 2 else "solver_error"),
           "epsilon_FWIT": args.epsilon, "requested": None, "realized": None,
           "R": None, "FOPT": None, "FWIT": None,
           "solver_gap": None if result.mip_gap is None else float(result.mip_gap)}
    if yi:
        out["regimes"] = None
    if result.x is not None:
        q = {w: float(result.x[k]) for w, k in qi.items()}
        r = {w: float(result.x[k]) for w, k in ri.items()}
        R, fopt, fwit = evaluate(p, q, r)
        out.update(requested=q, realized=r, R=R, FOPT=fopt, FWIT=fwit)
        if yi:
            out["regimes"] = {w: int(round(result.x[k])) for w, k in yi.items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
