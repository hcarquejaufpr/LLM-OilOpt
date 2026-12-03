#!/usr/bin/env python3
"""Exact MILP for the public P2 specification (SciPy/HiGHS backend)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class Expr:
    def __init__(self, terms=None, const=0.0):
        self.terms = dict(terms or {})
        self.const = float(const)

    def __add__(self, other):
        if not isinstance(other, Expr):
            other = Expr(const=other)
        terms = self.terms.copy()
        for i, a in other.terms.items():
            terms[i] = terms.get(i, 0.0) + a
        return Expr(terms, self.const + other.const)

    __radd__ = __add__

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + -other if isinstance(other, Expr) else self + -float(other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, a):
        return Expr({i: v * a for i, v in self.terms.items()}, self.const * a)

    __rmul__ = __mul__

    def value(self, x):
        return self.const + sum(a * x[i] for i, a in self.terms.items())


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows = []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        return Expr({i: 1.0})

    def row(self, expr, lo=-math.inf, hi=math.inf):
        self.rows.append((expr.terms, lo - expr.const, hi - expr.const))

    def eq(self, lhs, rhs):
        self.row(lhs - rhs, 0, 0)

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for k, (terms, _, _) in enumerate(self.rows):
            for j, a in terms.items():
                if a:
                    ii.append(k); jj.append(j); vv.append(a)
        a = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for j, coef in objective.terms.items():
            c[j] = -coef
        cons = LinearConstraint(a, [r[1] for r in self.rows], [r[2] for r in self.rows])
        return milp(c, integrality=self.integer,
                    bounds=Bounds(self.lower, self.upper), constraints=cons,
                    options={"mip_rel_gap": 1e-9})


def pwl(model, argument, data, name):
    """Graph of the public linear interpolation; one selected segment."""
    xs, ys = data["nodes"], data["values"]
    assert len(xs) == len(ys) and all(b > a for a, b in zip(xs, xs[1:]))
    select = [model.var(f"{name}_segment_{j}", binary=True) for j in range(len(xs)-1)]
    frac = [model.var(f"{name}_fraction_{j}", lo=0, hi=1) for j in range(len(xs)-1)]
    model.eq(sum(select), 1)
    for t, b in zip(frac, select):
        model.row(t-b, hi=0)
    model.eq(argument, sum((xs[j]*select[j] + (xs[j+1]-xs[j])*frac[j]
                            for j in range(len(select))), Expr()))
    value = model.var(f"{name}_value", lo=min(ys), hi=max(ys))
    model.eq(value, sum((ys[j]*select[j] + (ys[j+1]-ys[j])*frac[j]
                         for j in range(len(select))), Expr()))
    return value


def clip(model, deficit, q, well, dlo, dhi, qlo, qhi):
    """c=clip(deficit,0,q), with valid M from auxiliary interval bounds."""
    # The public intervals are used to derive M, never as rows on d or r.
    M = max(abs(dlo), abs(dhi), qhi, qhi-dlo, dhi-qlo) + 1.0
    c = model.var(f"clip_{well}", lo=0, hi=qhi)
    neg, mid, high = [model.var(f"{well}_clip_case_{s}", binary=True)
                      for s in ("negative", "interior", "above_q")]
    model.eq(neg+mid+high, 1)
    model.row(deficit - M*(1-neg), hi=0)
    model.row(deficit + M*(1-mid), lo=0)
    model.row(deficit-q - M*(1-mid), hi=0)
    model.row(deficit-q + M*(1-high), lo=0)
    for target, state in ((Expr(), neg), (deficit, mid), (q, high)):
        model.row(c-target-M*(1-state), hi=0)
        model.row(c-target+M*(1-state), lo=0)
    return c


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    domains = p["decision_variables"]["domains"]
    fixed = p["decision_variables"]["fixed"]
    q = {w: Expr(const=fixed[w]) if w in fixed else
         m.var(f"q_{w}", *domains[w]) for w in wells}
    m.row(sum(q.values()), hi=p["decision_variables"]["capacity_requested"])
    Q = (sum(q.values())-600)*(1/20)
    own2 = pwl(m, (q["INJECT3"]-80)*(1/20), p["pwl_functions"]["own2_INJECT3"], "own2")
    Q2 = pwl(m, Q, p["pwl_functions"]["Q2"], "Q2")
    r = {}
    for w in wells:
        a = p["layer1_deficit_models"][w]
        d = Expr(const=a.get("intercept", 0)) + a.get("own", 0)*(q[w]-80)*(1/20) + a.get("Q", 0)*Q
        if w == "INJECT3":
            d += a["own2"]*own2 + a["Q2"]*Q2
        qlo, qhi = (fixed[w], fixed[w]) if w in fixed else domains[w]
        c = clip(m, d, q[w], w, *p["deficit_bounds"][w], qlo, qhi)
        r[w] = m.var(f"r_{w}", lo=0, hi=qhi)
        m.eq(r[w], q[w]-c)
    R = sum(r.values())
    Z = (R-600)*(1/20)
    Z2 = pwl(m, Z, p["pwl_functions"]["Z2"], "Z2")
    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = Expr(const=fc["intercept"]) + sum(
        (fc[f"r{i}"]/20)*(r[w]-80) for i,w in enumerate(wells,1)) + fc["Z2"]*Z2
    fw = p["layer2"]["FWIT"]["coefficients"]
    FWIT = Expr(const=fw["intercept"]) + fw["Z"]*Z
    m.row(FWIT, hi=epsilon)
    regimes = {}
    if "experimental_extension" in p:
        ext = p["experimental_extension"]
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            y = m.var(f"regime_{w}", binary=True)
            regimes[w] = y
            qlo, qhi = domains[w]
            m.row(q[w]-threshold-(qhi-threshold)*y, hi=0)
            m.row(q[w]-threshold-(threshold-qlo)*y, lo=qlo-threshold)
            # The lower row is q >= qlo + (threshold-qlo)*y.
        m.row(sum(regimes.values()), hi=ext["max_high_regimes"])
        m.row(sum(q[w] for w in ext["wells"]), hi=ext["group_capacity"])
    return m, q, r, R, FOPT, FWIT, regimes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epsilon", type=float, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    m, q, r, R, FOPT, FWIT, regimes = build(p, args.epsilon)
    result = m.solve(FOPT)
    if result.status != 0 or result.x is None:
        raise RuntimeError(f"MILP failed: {result.message}")
    x = result.x
    output = {"status": "optimal",
              "epsilon_FWIT": args.epsilon,
              "requested": {w: q[w].value(x) for w in p["wells"]},
              "realized": {w: r[w].value(x) for w in p["wells"]},
              "R": R.value(x), "FOPT": FOPT.value(x), "FWIT": FWIT.value(x),
              "solver_gap": float(result.mip_gap)}
    if regimes:
        output["regimes"] = {w: int(round(y.value(x))) for w,y in regimes.items()}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
