#!/usr/bin/env python3
"""Exact mixed-integer formulation of the public P2 piecewise-linear model."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix


ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows = []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append((terms, lo, hi))

    def eq(self, terms, value=0):
        self.row(terms, value, value)

    def pwl(self, name, x, nodes, values):
        """Disaggregated segment graph: one active segment and its local fraction."""
        y = self.var(name)
        b = [self.var(f"{name}.segment.{j}", binary=True) for j in range(len(nodes)-1)]
        t = [self.var(f"{name}.fraction.{j}", lo=0) for j in range(len(b))]
        self.eq({k: 1 for k in b}, 1)
        for tj, bj in zip(t, b):
            self.row({tj: 1, bj: -1}, hi=0)
        xr, yr = {x: 1}, {y: 1}
        for j, (bj, tj) in enumerate(zip(b, t)):
            xr[bj], xr[tj] = -nodes[j], -(nodes[j+1]-nodes[j])
            yr[bj], yr[tj] = -values[j], -(values[j+1]-values[j])
        self.eq(xr)
        self.eq(yr)
        return y

    def solve(self, objective):
        matrix = lil_matrix((len(self.rows), len(self.names)))
        low, high = [], []
        for j, (terms, lo, hi) in enumerate(self.rows):
            for k, coef in terms.items():
                matrix[j, k] = coef
            low.append(lo)
            high.append(hi)
        c = np.zeros(len(self.names))
        c[objective] = -1
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix.tocsr(), low, high),
                    options={"mip_rel_gap": 1e-9})


def formulate(p, epsilon):
    m = Model()
    wells = p["wells"]
    decision = p["decision_variables"]
    q = {}
    for w in wells:
        if w in decision["fixed"]:
            v = decision["fixed"][w]
            q[w] = m.var("q."+w, v, v)
        else:
            lo, hi = decision["domains"][w]
            q[w] = m.var("q."+w, lo, hi)
    m.row({v: 1 for v in q.values()}, hi=decision["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    fs = p["pwl_functions"]
    own2 = m.pwl("PWL.own2_INJECT3", own3, **{k: fs["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = m.pwl("PWL.Q2", Q, **{k: fs["Q2"][k] for k in ("nodes", "values")})
    r = {}
    for w in wells:
        model = p["layer1_deficit_models"][w]
        d = m.var("deficit."+w)
        terms = {d: 1}
        intercept = model.get("intercept", 0) - 4*model.get("own", 0)
        if "own" in model:
            terms[q[w]] = -model["own"]/20
        if "Q" in model:
            terms[Q] = -model["Q"]
        if "own2" in model:
            terms[own2] = -model["own2"]
        if "Q2" in model:
            terms[Q2] = -model["Q2"]
        m.eq(terms, intercept)
        # All published upper deficit bounds are below the corresponding
        # minimum q, so clip(d,0,q) = max(d,0) throughout the public domain.
        dl, du = p["deficit_bounds"][w]
        q_min = decision["fixed"].get(w, decision["domains"].get(w, [None])[0])
        if du >= q_min:
            raise ValueError("upper clipping is not redundant for " + w)
        a = m.var("positive_deficit."+w)
        if dl == du == 0:
            m.eq({a: 1})
        else:
            b = m.var("deficit_positive."+w, binary=True)
            m.row({a: 1}, lo=0)
            m.row({a: 1, d: -1}, lo=0)
            m.row({a: 1, d: -1, b: -dl}, hi=-dl)
            m.row({a: 1, b: -du}, hi=0)
        r[w] = m.var("r."+w)
        m.eq({r[w]: 1, q[w]: -1, a: 1})
    Z = m.var("Z")
    m.eq({Z: 20, **{v: -1 for v in r.values()}}, -600)
    Z2 = m.pwl("PWL.Z2", Z, **{k: fs["Z2"][k] for k in ("nodes", "values")})
    fc = p["layer2"]["FOPT"]["coefficients"]
    fopt = m.var("FOPT")
    terms = {fopt: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        terms[r[w]] = -fc[f"r{i}"]/20
    m.eq(terms, fc["intercept"] - 4*sum(fc[f"r{i}"] for i in range(1, len(wells)+1)))
    wc = p["layer2"]["FWIT"]["coefficients"]
    fwit = m.var("FWIT")
    m.eq({fwit: 1, Z: -wc["Z"]}, wc["intercept"])
    m.row({fwit: 1}, hi=epsilon)
    regimes = {}
    if "experimental_extension" in p:
        e = p["experimental_extension"]
        threshold = e["regime_threshold"]
        for w in e["wells"]:
            lo, hi = decision["domains"][w]
            y = m.var("regime."+w, binary=True)
            regimes[w] = y
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({v: 1 for v in regimes.values()}, hi=e["max_high_regimes"])
        m.row({q[w]: 1 for w in e["wells"]}, hi=e["group_capacity"])
    return m, q, r, fopt, fwit, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    m, q, r, fopt, fwit, regimes = formulate(p, args.epsilon)
    result = m.solve(fopt)
    out = {"status": "optimal" if result.status == 0 else
           "infeasible" if result.status == 2 else "solver_error",
           "epsilon_FWIT": args.epsilon, "requested": None, "realized": None,
           "R": None, "FOPT": None, "FWIT": None, "solver_gap": None}
    if result.x is not None:
        x = result.x
        out.update(requested={w: float(x[k]) for w, k in q.items()},
                   realized={w: float(x[k]) for w, k in r.items()},
                   R=float(sum(x[k] for k in r.values())),
                   FOPT=float(x[fopt]), FWIT=float(x[fwit]),
                   solver_gap=float(result.mip_gap))
        if regimes:
            out["regimes"] = {w: int(round(x[k])) for w, k in regimes.items()}
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    if result.status != 0:
        raise SystemExit(f"MILP status {result.status}: {result.message}")


if __name__ == "__main__":
    main()
