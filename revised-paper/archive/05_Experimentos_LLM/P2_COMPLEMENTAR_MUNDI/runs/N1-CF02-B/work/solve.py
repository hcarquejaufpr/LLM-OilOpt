#!/usr/bin/env python3
"""Exact MILP for the public P2 problem. Requires SciPy/HiGHS."""
from __future__ import annotations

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
        self.names = []
        self.lb = []
        self.ub = []
        self.integer = []
        self.rows = []
        self.row_lb = []
        self.row_ub = []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lo)
        self.ub.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append(terms)
        self.row_lb.append(lo)
        self.row_ub.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                if v:
                    rr.append(i)
                    cc.append(j)
                    vv.append(v)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for j, v in objective.items():
            c[j] = v
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(a, self.row_lb, self.row_ub),
                    options={"mip_rel_gap": 1e-9})


def pwl(m, name, x, table):
    """Exact graph of continuous linear interpolation with segment binaries."""
    xs, ys = table["nodes"], table["values"]
    assert len(xs) == len(ys) and len(xs) >= 2
    assert all(xs[j] < xs[j + 1] for j in range(len(xs) - 1))
    y = m.var(name)
    b = [m.var(f"{name}_segment_{j}", binary=True) for j in range(len(xs) - 1)]
    t = [m.var(f"{name}_fraction_{j}", lo=0, hi=1) for j in range(len(xs) - 1)]
    m.eq({k: 1 for k in b}, 1)
    for bj, tj in zip(b, t):
        m.row({tj: 1, bj: -1}, hi=0)
    xrow = {x: 1}
    yrow = {y: 1}
    for j, (bj, tj) in enumerate(zip(b, t)):
        xrow[bj] = -xs[j]
        xrow[tj] = -(xs[j + 1] - xs[j])
        yrow[bj] = -ys[j]
        yrow[tj] = -(ys[j + 1] - ys[j])
    m.eq(xrow, 0)
    m.eq(yrow, 0)
    return y


def build(p, epsilon):
    m = MILP()
    wells = p["wells"]
    dv = p["decision_variables"]
    q, r = {}, {}
    for w in wells:
        lo, hi = ([dv["fixed"][w]] * 2 if w in dv["fixed"] else dv["domains"][w])
        q[w] = m.var("q_" + w, lo, hi)
        r[w] = m.var("r_" + w)
    m.row({q[w]: 1 for w in wells}, hi=dv["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 1, **{q[w]: -1 / 20 for w in wells}}, -30)
    own3 = m.var("own_INJECT3")
    m.eq({own3: 1, q["INJECT3"]: -1 / 20}, -4)
    tables = p["pwl_functions"]
    own2 = pwl(m, "own2_INJECT3", own3, tables["own2_INJECT3"])
    Q2 = pwl(m, "Q2", Q, tables["Q2"])

    for w in wells:
        coeff = p["layer1_deficit_models"][w]
        if not coeff:
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d = m.var("deficit_" + w)
        c = m.var("clipped_deficit_" + w, lo=0)
        branch = m.var("positive_deficit_" + w, binary=True)
        drow = {d: 1}
        rhs = coeff.get("intercept", 0)
        if "own" in coeff:
            drow[q[w]] = -coeff["own"] / 20
            rhs -= 4 * coeff["own"]
        if "Q" in coeff:
            drow[Q] = -coeff["Q"]
        if "own2" in coeff:
            drow[own2] = -coeff["own2"]
        if "Q2" in coeff:
            drow[Q2] = -coeff["Q2"]
        m.eq(drow, rhs)
        dlo, dhi = p["deficit_bounds"][w]
        qlo = dv["fixed"].get(w, dv["domains"].get(w, [None])[0])
        if dhi >= qlo:
            raise ValueError(f"Upper clip may activate for {w}; three-way clip needed")
        # Bounds appear only as valid Big-M coefficients, never as bounds on d.
        Mneg, Mpos = max(0, -dlo) + 1e-7, max(0, dhi) + 1e-7
        m.row({c: 1, d: -1}, lo=0)
        m.row({c: 1, d: -1, branch: Mneg}, hi=Mneg)
        m.row({c: 1, branch: -Mpos}, hi=0)
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)

    R = m.var("R")
    m.eq({R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = m.var("Z")
    m.eq({Z: 1, R: -1 / 20}, -30)
    Z2 = pwl(m, "Z2", Z, tables["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    if fw["Z"] <= 0:
        raise ValueError("Expected positive FWIT slope")
    m.row({Z: 1}, hi=(epsilon - fw["intercept"]) / fw["Z"])
    f = p["layer2"]["FOPT"]["coefficients"]
    objective = {r[w]: -f[f"r{i}"] / 20 for i, w in enumerate(wells, 1)}
    objective[Z2] = -f["Z2"]
    return m, q, r, R, Z, Z2, objective


def interpolate(x, table):
    xs, ys = table["nodes"], table["values"]
    if x < xs[0] - 1e-6 or x > xs[-1] + 1e-6:
        raise ValueError("Solution outside public PWL nodes")
    x = min(max(x, xs[0]), xs[-1])
    for j in range(len(xs) - 1):
        if x <= xs[j + 1]:
            return ys[j] + (ys[j + 1] - ys[j]) * (x - xs[j]) / (xs[j + 1] - xs[j])
    return ys[-1]


def verify(p, q, r, epsilon):
    """Independent evaluation of all public functions at the MILP solution."""
    Q = (sum(q.values()) - 600) / 20
    t = p["pwl_functions"]
    for w in p["wells"]:
        coef = p["layer1_deficit_models"][w]
        own = (q[w] - 80) / 20
        d = coef.get("intercept", 0) + coef.get("own", 0) * own + coef.get("Q", 0) * Q
        d += coef.get("own2", 0) * interpolate(own, t["own2_INJECT3"]) if "own2" in coef else 0
        d += coef.get("Q2", 0) * interpolate(Q, t["Q2"]) if "Q2" in coef else 0
        if abs(r[w] - (q[w] - min(max(d, 0), q[w]))) > 2e-5:
            raise RuntimeError(f"Realized flow mismatch for {w}")
    R = sum(r.values())
    Z = (R - 600) / 20
    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = fc["intercept"] + sum(fc[f"r{i}"] * (r[w] - 80) / 20 for i, w in enumerate(p["wells"], 1))
    FOPT += fc["Z2"] * interpolate(Z, t["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    FWIT = fw["intercept"] + fw["Z"] * Z
    if FWIT > epsilon + 1e-4:
        raise RuntimeError("FWIT exceeds epsilon")
    return R, FOPT, FWIT


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    if "experimental_extension" in p:
        raise ValueError("Experimental extension requires an explicit MILP encoding")
    m, qidx, ridx, Ridx, Zidx, Z2idx, objective = build(p, args.epsilon)
    result = m.solve(objective)
    if result.status == 2:
        answer = {"status": "infeasible", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None}
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(answer, indent=2) + "\n")
        return
    if result.x is None:
        raise RuntimeError(f"MILP failed: {result.message}")
    if result.status != 0:
        raise RuntimeError(f"MILP did not prove optimality: {result.message}")
    q = {w: float(result.x[j]) for w, j in qidx.items()}
    r = {w: float(result.x[j]) for w, j in ridx.items()}
    R, FOPT, FWIT = verify(p, q, r, args.epsilon)
    answer = {"status": "optimal", "epsilon_FWIT": args.epsilon,
              "requested": q, "realized": r, "R": R, "FOPT": FOPT,
              "FWIT": FWIT, "solver_gap": float(result.mip_gap)}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(answer, indent=2) + "\n")


if __name__ == "__main__":
    main()
