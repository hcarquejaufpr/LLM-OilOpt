#!/usr/bin/env python3
"""Exact MILP representation of the public P2 piecewise-linear model."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class LinearModel:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.lower, self.upper = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        j = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lo)
        self.ub.append(1 if binary else hi)
        self.integrality.append(1 if binary else 0)
        return j

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({j: v for j, v in terms.items() if v})
        self.lower.append(lo)
        self.upper.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, label, x, table):
        """One active segment, with a local distance in [0,1]."""
        xs, ys = table["nodes"], table["values"]
        y = self.var(label)
        seg, frac = [], []
        for k in range(len(xs) - 1):
            b = self.var(f"{label}_segment_{k}", binary=True)
            t = self.var(f"{label}_fraction_{k}", lo=0)
            seg.append(b)
            frac.append(t)
            self.row({t: 1, b: -1}, hi=0)
        self.eq({b: 1 for b in seg}, 1)
        self.eq({x: 1, **{b: -xs[k] for k, b in enumerate(seg)},
                 **{t: -(xs[k + 1] - xs[k]) for k, t in enumerate(frac)}}, 0)
        self.eq({y: 1, **{b: -ys[k] for k, b in enumerate(seg)},
                 **{t: -(ys[k + 1] - ys[k]) for k, t in enumerate(frac)}}, 0)
        return y

    def matrices(self):
        i, j, v = [], [], []
        for k, row in enumerate(self.rows):
            for col, coef in row.items():
                i.append(k); j.append(col); v.append(coef)
        a = coo_matrix((v, (i, j)), shape=(len(self.rows), len(self.names))).tocsr()
        return LinearConstraint(a, self.lower, self.upper)


def build(p, epsilon):
    m = LinearModel()
    wells = p["wells"]
    q, r = {}, {}
    for w in wells:
        if w in p["decision_variables"]["fixed"]:
            fixed = p["decision_variables"]["fixed"][w]
            q[w] = m.var("q_" + w, fixed, fixed)
        else:
            lo, hi = p["decision_variables"]["domains"][w]
            q[w] = m.var("q_" + w, lo, hi)
    m.row({j: 1 for j in q.values()}, hi=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{j: -1 for j in q.values()}}, -600)
    own = m.var("own_INJECT3")
    m.eq({own: 20, q["INJECT3"]: -1}, -80)
    own2 = m.pwl("own2_INJECT3", own, p["pwl_functions"]["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, p["pwl_functions"]["Q2"])

    for w in wells:
        model = p["layer1_deficit_models"][w]
        if not model:
            r[w] = m.var("r_" + w)
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d = m.var("deficit_" + w)
        terms = {d: 1, q[w]: -model.get("own", 0) / 20,
                 Q: -model.get("Q", 0)}
        rhs = model.get("intercept", 0) - 4 * model.get("own", 0)
        if w == "INJECT3":
            terms[own2] = -model["own2"]
            terms[Q2] = -model["Q2"]
        m.eq(terms, rhs)
        clipped = m.var("clipped_" + w, lo=0)
        active = m.var("clip_active_" + w, binary=True)
        lo, hi = p["deficit_bounds"][w]
        # Slight outward rounding protects the published decimal bounds.
        lo -= 1e-7; hi += 1e-7
        m.row({clipped: 1, d: -1}, lo=0)
        m.row({clipped: 1, d: -1, active: -lo}, hi=-lo)
        m.row({clipped: 1, active: -hi}, hi=0)
        r[w] = m.var("r_" + w)
        m.eq({r[w]: 1, q[w]: -1, clipped: 1}, 0)

    ext = p.get("experimental_extension")
    regimes = {}
    if ext:
        for w in ext["wells"]:
            y = m.var("regime_" + w, binary=True)
            regimes[w] = y
            lo, hi = p["decision_variables"]["domains"][w]
            t = ext["regime_threshold"]
            m.row({q[w]: 1, y: -(hi - t)}, hi=t)
            m.row({q[w]: 1, y: -(t - lo)}, lo=lo)
        m.row({y: 1 for y in regimes.values()}, hi=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])

    R = m.var("R")
    m.eq({R: 1, **{j: -1 for j in r.values()}}, 0)
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, p["pwl_functions"]["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.eq({FWIT: 1, Z: -fw["Z"]}, fw["intercept"])
    m.row({FWIT: 1}, hi=epsilon)
    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    terms = {FOPT: 1, Z2: -fc["Z2"]}
    for k, w in enumerate(wells, 1):
        terms[r[w]] = -fc[f"r{k}"] / 20
    m.eq(terms, fc["intercept"] - 4 * sum(fc[f"r{k}"] for k in range(1, len(wells) + 1)))
    return m, q, r, regimes, R, FOPT, FWIT


def solve(epsilon, output):
    p = json.loads(PUBLIC.read_text())
    m, q, r, regimes, R, FOPT, FWIT = build(p, epsilon)
    c = np.zeros(len(m.names)); c[FOPT] = -1
    result = milp(c, integrality=np.array(m.integrality),
                  bounds=Bounds(m.lb, m.ub), constraints=m.matrices(),
                  options={"mip_rel_gap": 1e-8, "time_limit": 110})
    if result.x is None:
        payload = {"status": "infeasible" if result.status == 2 else "error",
                   "epsilon_FWIT": epsilon, "message": result.message,
                   "solver_gap": None}
    else:
        x = result.x
        payload = {"status": "optimal" if result.status == 0 else "feasible_limit",
                   "epsilon_FWIT": epsilon,
                   "requested": {w: float(x[j]) for w, j in q.items()},
                   "realized": {w: float(x[j]) for w, j in r.items()},
                   "R": float(x[R]), "FOPT": float(x[FOPT]),
                   "FWIT": float(x[FWIT]),
                   "solver_gap": float(result.mip_gap)}
        if regimes:
            payload["regimes"] = {w: int(round(x[j])) for w, j in regimes.items()}
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(payload, indent=2) + "\n")
    return 0 if result.x is not None else 2


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    raise SystemExit(solve(args.epsilon, args.output))
