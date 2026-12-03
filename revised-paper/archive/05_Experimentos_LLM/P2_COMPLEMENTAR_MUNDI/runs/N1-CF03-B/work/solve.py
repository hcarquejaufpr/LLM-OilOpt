#!/usr/bin/env python3
"""Exact MILP for the public P2 problem. Requires local SciPy/HiGHS."""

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
        self.names = []
        self.lb = []
        self.ub = []
        self.integer = []
        self.rows = []
        self.row_lb = []
        self.row_ub = []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        j = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else float(lo))
        self.ub.append(1.0 if binary else float(hi))
        self.integer.append(1 if binary else 0)
        return j

    def row(self, terms, lo=-math.inf, hi=math.inf):
        terms = {j: float(v) for j, v in terms.items() if v != 0}
        self.rows.append(terms)
        self.row_lb.append(float(lo))
        self.row_ub.append(float(hi))

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, nodes, values):
        """Graph of linear interpolation, using adjacent lambda variables."""
        n = len(nodes)
        assert n == len(values) and n >= 2
        lam = [self.var(f"{name}.lambda[{j}]", 0, 1) for j in range(n)]
        seg = [self.var(f"{name}.segment[{j}]", binary=True) for j in range(n - 1)]
        y = self.var(f"{name}.value")
        self.eq({j: 1 for j in lam}, 1)
        self.eq({j: 1 for j in seg}, 1)
        self.eq({x: 1, **{j: -nodes[k] for k, j in enumerate(lam)}}, 0)
        self.eq({y: 1, **{j: -values[k] for k, j in enumerate(lam)}}, 0)
        for k, j in enumerate(lam):
            terms = {j: 1}
            if k > 0:
                terms[seg[k - 1]] = -1
            if k < n - 1:
                terms[seg[k]] = -1
            self.row(terms, hi=0)
        return y

    def matrices(self):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                rr.append(i)
                cc.append(j)
                vv.append(v)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return Bounds(self.lb, self.ub), LinearConstraint(a, self.row_lb, self.row_ub)


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    dv = p["decision_variables"]
    q = {}
    for w in wells:
        if w in dv["fixed"]:
            v = dv["fixed"][w]
            q[w] = m.var(f"q.{w}", v, v)
        else:
            lo, hi = dv["domains"][w]
            q[w] = m.var(f"q.{w}", lo, hi)
    m.row({j: 1 for j in q.values()}, hi=dv["capacity_requested"])

    Q = m.var("Q")
    m.eq({Q: 20, **{j: -1 for j in q.values()}}, -600)
    own = {}
    for w in wells:
        own[w] = m.var(f"own.{w}")
        m.eq({own[w]: 20, q[w]: -1}, -80)

    pwls = p["pwl_functions"]
    f = pwls["own2_INJECT3"]
    own2 = m.pwl("own2_INJECT3", own["INJECT3"], f["nodes"], f["values"])
    f = pwls["Q2"]
    Q2 = m.pwl("Q2", Q, f["nodes"], f["values"])

    r, deficits, clips = {}, {}, {}
    for w in wells:
        coeff = p["layer1_deficit_models"][w]
        d = deficits[w] = m.var(f"deficit.{w}")
        terms = {d: 1}
        for label, j in (("own", own[w]), ("Q", Q), ("own2", own2), ("Q2", Q2)):
            if label in coeff:
                terms[j] = terms.get(j, 0) - coeff[label]
        m.eq(terms, coeff.get("intercept", 0))

        c = clips[w] = m.var(f"clip.{w}", 0)
        lo, hi = p["deficit_bounds"][w]
        if lo == hi == 0:
            m.eq({c: 1}, 0)
        else:
            # Bounds are used only as valid M constants, with a rounding cushion.
            L, U = lo - 1e-6, hi + 1e-6
            b = m.var(f"positive_deficit.{w}", binary=True)
            m.row({c: 1, d: -1}, lo=0)
            m.row({c: 1, b: -U}, hi=0)
            m.row({c: 1, d: -1, b: -L}, hi=-L)
        r[w] = m.var(f"r.{w}")
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)

    R = m.var("R")
    m.eq({R: 1, **{j: -1 for j in r.values()}}, 0)
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    f = pwls["Z2"]
    Z2 = m.pwl("Z2", Z, f["nodes"], f["values"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    terms = {FOPT: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        terms[r[w]] = -fc[f"r{i}"] / 20
    m.eq(terms, fc["intercept"] - 4 * sum(fc[f"r{i}"] for i in range(1, len(wells) + 1)))

    fw = p["layer2"]["FWIT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.eq({FWIT: 1, Z: -fw["Z"]}, fw["intercept"])
    m.row({FWIT: 1}, hi=epsilon)

    regimes = {}
    if "experimental_extension" in p:
        e = p["experimental_extension"]
        for w in e["wells"]:
            b = regimes[w] = m.var(f"regime.{w}", binary=True)
            lo, hi = dv["domains"][w]
            t = e["regime_threshold"]
            m.row({q[w]: 1, b: -(hi - t)}, hi=t)
            m.row({q[w]: 1, b: -(t - lo)}, lo=lo)
        m.row({j: 1 for j in regimes.values()}, hi=e["max_high_regimes"])
        m.row({q[w]: 1 for w in e["wells"]}, hi=e["group_capacity"])

    return m, {"q": q, "r": r, "R": R, "FOPT": FOPT, "FWIT": FWIT, "regimes": regimes}


def solve(epsilon, output):
    p = json.loads(PUBLIC.read_text())
    m, v = build(p, epsilon)
    bounds, constraints = m.matrices()
    objective = np.zeros(len(m.names))
    objective[v["FOPT"]] = -1
    result = milp(objective, integrality=m.integer, bounds=bounds,
                  constraints=constraints, options={"mip_rel_gap": 1e-9})
    record = {"status": "optimal" if result.status == 0 else result.message,
              "epsilon_FWIT": epsilon}
    if result.x is not None:
        x = result.x
        record.update({
            "requested": {w: float(x[j]) for w, j in v["q"].items()},
            "realized": {w: float(x[j]) for w, j in v["r"].items()},
            "R": float(x[v["R"]]), "FOPT": float(x[v["FOPT"]]),
            "FWIT": float(x[v["FWIT"]]),
            "solver_gap": float(getattr(result, "mip_gap", math.nan)),
        })
        if v["regimes"]:
            record["regimes"] = {w: int(round(x[j])) for w, j in v["regimes"].items()}
    else:
        record.update({"requested": None, "realized": None, "R": None,
                       "FOPT": None, "FWIT": None, "solver_gap": None})
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    return result.status


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--epsilon", type=float, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error("epsilon must be finite")
    raise SystemExit(0 if solve(args.epsilon, args.output) == 0 else 2)
