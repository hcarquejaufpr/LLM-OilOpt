#!/usr/bin/env python3
"""Exact MILP for the public P2 requested-to-realized model."""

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
        self.names, self.lb, self.ub, self.integer = [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lo)
        self.ub.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append(terms)
        self.row_lb.append(lo)
        self.row_ub.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, key, argument, data):
        nodes = data["nodes"]
        values = data["values"]
        n = len(nodes)
        val = self.var(key + "_value")
        lam = [self.var(f"{key}_lambda_{j}", 0, 1) for j in range(n)]
        seg = [self.var(f"{key}_segment_{j}", binary=True) for j in range(n - 1)]
        self.eq({j: 1 for j in lam}, 1)
        self.eq({j: 1 for j in seg}, 1)
        self.eq({argument: 1, **{lam[j]: -nodes[j] for j in range(n)}}, 0)
        self.eq({val: 1, **{lam[j]: -values[j] for j in range(n)}}, 0)
        for j in range(n):
            terms = {lam[j]: 1}
            if j > 0:
                terms[seg[j - 1]] = -1
            if j < n - 1:
                terms[seg[j]] = -1
            self.row(terms, hi=0)
        return val

    def matrices(self):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                if v:
                    rr.append(i)
                    cc.append(j)
                    vv.append(v)
        A = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return Bounds(self.lb, self.ub), LinearConstraint(A, self.row_lb, self.row_ub)


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    q = {}
    for w in wells:
        if w in p["decision_variables"]["fixed"]:
            v = p["decision_variables"]["fixed"][w]
            q[w] = m.var("q_" + w, v, v)
        else:
            lo, hi = p["decision_variables"]["domains"][w]
            q[w] = m.var("q_" + w, lo, hi)
    m.row({v: 1 for v in q.values()}, hi=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 1, **{v: -1 / 20 for v in q.values()}}, -30)
    own3 = m.var("own_INJECT3")
    m.eq({own3: 1, q["INJECT3"]: -1 / 20}, -4)
    own2 = m.pwl("own2_INJECT3", own3, p["pwl_functions"]["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, p["pwl_functions"]["Q2"])

    r = {}
    for w in wells:
        c = p["layer1_deficit_models"][w]
        if not c:
            r[w] = m.var("r_" + w)
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d = m.var("deficit_" + w)
        terms = {d: 1, Q: -c.get("Q", 0), Q2: -c.get("Q2", 0), own2: -c.get("own2", 0)}
        if "own" in c:
            terms[q[w]] = -c["own"] / 20
        m.eq(terms, c.get("intercept", 0) - 4 * c.get("own", 0))
        L, U = p["deficit_bounds"][w]
        q_min = (p["decision_variables"]["fixed"].get(w)
                 or p["decision_variables"]["domains"][w][0])
        if not U < q_min:
            raise ValueError(f"Upper clipping branch is possible for {w}")
        x = m.var("clipped_deficit_" + w)
        b = m.var("positive_deficit_" + w, binary=True)
        # x=max(d,0); L and U occur only as Big-M coefficients.
        m.row({x: 1, d: -1}, lo=0)
        m.row({x: 1}, lo=0)
        m.row({x: 1, d: -1, b: -L}, hi=-L)
        m.row({x: 1, b: -U}, hi=0)
        r[w] = m.var("r_" + w)
        m.eq({r[w]: 1, q[w]: -1, x: 1}, 0)

    Z = m.var("Z")
    m.eq({Z: 1, **{v: -1 / 20 for v in r.values()}}, -30)
    Z2 = m.pwl("Z2", Z, p["pwl_functions"]["Z2"])
    ext = p["experimental_extension"]
    regimes = {}
    for w in ext["wells"]:
        y = m.var("regime_" + w, binary=True)
        regimes[w] = y
        lo, hi = p["decision_variables"]["domains"][w]
        t = ext["regime_threshold"]
        # q <= t + (hi-t)y; q >= lo + (t-lo)y.
        m.row({q[w]: 1, y: -(hi - t)}, hi=t)
        m.row({q[w]: 1, y: -(t - lo)}, lo=lo)
    m.row({regimes[w]: 1 for w in ext["wells"]}, hi=ext["max_high_regimes"])
    m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])

    f = p["layer2"]["FOPT"]["coefficients"]
    fw = p["layer2"]["FWIT"]["coefficients"]
    m.row({Z: fw["Z"]}, hi=epsilon - fw["intercept"])
    objective = np.zeros(len(m.names))
    for i, w in enumerate(wells, 1):
        objective[r[w]] = -f[f"r{i}"] / 20
    objective[Z2] = -f["Z2"]
    return m, objective, q, r, Z, Z2, regimes


def interpolate(spec, x):
    nodes, values = spec["nodes"], spec["values"]
    if x < nodes[0] - 1e-7 or x > nodes[-1] + 1e-7:
        raise ValueError("PWL argument outside public nodes")
    j = int(np.searchsorted(nodes, x, side="right") - 1)
    j = min(max(j, 0), len(nodes) - 2)
    return values[j] + (x - nodes[j]) * (values[j + 1] - values[j]) / (nodes[j + 1] - nodes[j])


def evaluate(p, requested):
    Q = (sum(requested.values()) - 600) / 20
    Q2 = interpolate(p["pwl_functions"]["Q2"], Q)
    realized = {}
    for w, q in requested.items():
        c = p["layer1_deficit_models"][w]
        own = (q - 80) / 20
        d = (c.get("intercept", 0) + c.get("own", 0) * own + c.get("Q", 0) * Q
             + c.get("Q2", 0) * Q2)
        if "own2" in c:
            d += c["own2"] * interpolate(p["pwl_functions"]["own2_INJECT3"], own)
        realized[w] = q - min(max(d, 0), q)
    R = sum(realized.values())
    Z = (R - 600) / 20
    f = p["layer2"]["FOPT"]["coefficients"]
    FOPT = f["intercept"] + sum(f[f"r{i}"] * (realized[w] - 80) / 20
                                  for i, w in enumerate(p["wells"], 1))
    FOPT += f["Z2"] * interpolate(p["pwl_functions"]["Z2"], Z)
    fw = p["layer2"]["FWIT"]["coefficients"]
    FWIT = fw["intercept"] + fw["Z"] * Z
    return realized, R, FOPT, FWIT


def solve(epsilon):
    p = json.loads(PUBLIC.read_text())
    if not math.isfinite(epsilon):
        raise ValueError("epsilon must be finite")
    m, objective, q, r, Z, Z2, regimes = build(p, epsilon)
    bounds, constraints = m.matrices()
    result = milp(objective, integrality=m.integer, bounds=bounds,
                  constraints=constraints,
                  options={"mip_rel_gap": 1e-9, "time_limit": 300})
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(result.status, "error")
    out = {"status": status, "epsilon_FWIT": epsilon, "requested": None,
           "realized": None, "R": None, "FOPT": None, "FWIT": None,
           "solver_gap": float(result.mip_gap) if getattr(result, "mip_gap", None) is not None else None,
           "regimes": None}
    if result.x is not None:
        requested = {w: float(result.x[j]) for w, j in q.items()}
        realized, R, FOPT, FWIT = evaluate(p, requested)
        modeled_r_error = max(abs(realized[w] - result.x[r[w]]) for w in q)
        if modeled_r_error > 1e-5 or FWIT > epsilon + 1e-5:
            raise RuntimeError(f"solution verification failed: r error {modeled_r_error}, FWIT {FWIT}")
        out.update(requested=requested, realized=realized, R=R, FOPT=FOPT,
                   FWIT=FWIT, regimes={w: int(round(result.x[j])) for w, j in regimes.items()})
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    try:
        out = solve(args.epsilon)
    except Exception as exc:
        out = {"status": "error", "epsilon_FWIT": args.epsilon, "requested": None,
               "realized": None, "R": None, "FOPT": None, "FWIT": None,
               "solver_gap": None, "regimes": None, "error": str(exc)}
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
