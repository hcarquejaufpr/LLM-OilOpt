#!/usr/bin/env python3
"""Exact disjunctive MILP for the public P2 problem (SciPy/HiGHS)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "shared/problema_p2_public.json").read_text())
WELLS = DATA["wells"]


class Model:
    def __init__(self):
        self.names, self.lo, self.hi, self.integer = [], [], [], []
        self.rows, self.row_lo, self.row_hi = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lo.append(0.0 if binary else lo)
        self.hi.append(1.0 if binary else hi)
        self.integer.append(int(binary))
        return i

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append(terms)
        self.row_lo.append(lo)
        self.row_hi.append(hi)

    def equal(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, nodes, values):
        """Exact union of adjacent line segments, including shared endpoints."""
        n = len(nodes)
        y = self.var(name)
        lam = [self.var(f"{name}_lambda_{j}", 0, 1) for j in range(n)]
        seg = [self.var(f"{name}_segment_{j}", binary=True) for j in range(n - 1)]
        self.equal({j: 1 for j in seg}, 1)
        self.equal({j: 1 for j in lam}, 1)
        self.equal({x: 1, **{j: -float(nodes[k]) for k, j in enumerate(lam)}}, 0)
        self.equal({y: 1, **{j: -float(values[k]) for k, j in enumerate(lam)}}, 0)
        for k, j in enumerate(lam):
            terms = {j: 1}
            if k > 0:
                terms[seg[k - 1]] = -1
            if k < n - 1:
                terms[seg[k]] = -1
            self.row(terms, hi=0)
        return y

    def matrix(self):
        rr, cc, vv = [], [], []
        for i, terms in enumerate(self.rows):
            for j, v in terms.items():
                if v:
                    rr.append(i); cc.append(j); vv.append(v)
        return coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()


def build(epsilon):
    m = Model()
    dom = DATA["decision_variables"]["domains"]
    q = {}
    for w in WELLS:
        bounds = [DATA["decision_variables"]["fixed"][w]] * 2 if w == "INJECT1" else dom[w]
        q[w] = m.var("q_" + w, *bounds)
    m.row({i: 1 for i in q.values()}, hi=DATA["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.equal({Q: 20, **{i: -1 for i in q.values()}}, -600)
    p = DATA["pwl_functions"]
    own3 = m.var("own_INJECT3")
    m.equal({own3: 20, q["INJECT3"]: -1}, -80)
    own3sq = m.pwl("own2_INJECT3", own3, **{k: p["own2_INJECT3"][k] for k in ("nodes", "values")})
    Qsq = m.pwl("Q2", Q, p["Q2"]["nodes"], p["Q2"]["values"])
    deficit, clip, r = {}, {}, {}
    for w in WELLS:
        d = DATA["layer1_deficit_models"][w]
        L, U = DATA["deficit_bounds"][w]
        if not L < min(DATA["decision_variables"]["fixed"].get(w, math.inf), dom.get(w, [math.inf])[0]) or not U < (dom.get(w, [79.5])[0] if w != "INJECT1" else 79.5):
            raise ValueError("Public deficit bound does not certify deficit < q")
        deficit[w] = m.var("deficit_" + w)
        terms = {deficit[w]: 1, Q: -d.get("Q", 0), own3sq: -d.get("own2", 0), Qsq: -d.get("Q2", 0)}
        if "own" in d:
            terms[q[w]] = -d["own"] / 20
            intercept = d.get("intercept", 0) - 4 * d["own"]
        else:
            intercept = d.get("intercept", 0)
        m.equal(terms, intercept)
        clip[w] = m.var("clip_" + w)
        if L == U == 0:
            m.equal({clip[w]: 1}, 0)
        else:
            b = m.var("clip_positive_" + w, binary=True)
            # c=max(0,d), using L,U only as valid disjunction constants.
            m.row({clip[w]: 1}, lo=0)
            m.row({clip[w]: 1, deficit[w]: -1}, lo=0)
            m.row({clip[w]: 1, b: -U}, hi=0)
            m.row({clip[w]: 1, deficit[w]: -1, b: -L}, hi=-L)
        r[w] = m.var("r_" + w)
        m.equal({r[w]: 1, q[w]: -1, clip[w]: 1}, 0)
    Z = m.var("Z")
    m.equal({Z: 20, **{i: -1 for i in r.values()}}, -600)
    Zsq = m.pwl("Z2", Z, p["Z2"]["nodes"], p["Z2"]["values"])
    fw = DATA["layer2"]["FWIT"]["coefficients"]
    m.row({Z: 1}, hi=(epsilon - fw["intercept"]) / fw["Z"])
    ext = DATA.get("experimental_extension")
    regimes = {}
    if ext:
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            lo, hi = dom[w]
            b = m.var("regime_" + w, binary=True)
            regimes[w] = b
            m.row({q[w]: 1, b: -(hi - threshold)}, hi=threshold)
            m.row({q[w]: 1, b: -(threshold - lo)}, lo=lo)
        m.row({i: 1 for i in regimes.values()}, hi=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    f = DATA["layer2"]["FOPT"]["coefficients"]
    objective = np.zeros(len(m.names))
    for k, w in enumerate(WELLS, 1):
        objective[r[w]] = -f[f"r{k}"] / 20000  # FOPT scaled by 1000
    objective[Zsq] = -f["Z2"] / 1000
    return m, objective, q, r, regimes


def interp(key, x):
    p = DATA["pwl_functions"][key]
    return float(np.interp(x, p["nodes"], p["values"]))


def evaluate(requested):
    Q = (sum(requested.values()) - 600) / 20
    d = {}
    for w in WELLS:
        c = DATA["layer1_deficit_models"][w]
        own = (requested[w] - 80) / 20
        d[w] = c.get("intercept", 0) + c.get("own", 0) * own + c.get("Q", 0) * Q
        if "own2" in c:
            d[w] += c["own2"] * interp("own2_INJECT3", own)
        d[w] += c.get("Q2", 0) * interp("Q2", Q)
    realized = {w: requested[w] - min(max(d[w], 0), requested[w]) for w in WELLS}
    R = sum(realized.values())
    Z = (R - 600) / 20
    f = DATA["layer2"]["FOPT"]["coefficients"]
    FOPT = f["intercept"] + sum(f[f"r{k}"] * (realized[w] - 80) / 20 for k, w in enumerate(WELLS, 1)) + f["Z2"] * interp("Z2", Z)
    fw = DATA["layer2"]["FWIT"]["coefficients"]
    FWIT = fw["intercept"] + fw["Z"] * Z
    return realized, R, FOPT, FWIT


def solve(epsilon):
    m, c, q, r, regimes = build(epsilon)
    result = milp(c, integrality=np.array(m.integer), bounds=Bounds(m.lo, m.hi),
                  constraints=LinearConstraint(m.matrix(), m.row_lo, m.row_hi),
                  options={"mip_rel_gap": 1e-9})
    out = {"status": {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(result.status, "error"),
           "epsilon_FWIT": epsilon, "requested": None, "realized": None, "R": None,
           "FOPT": None, "FWIT": None, "solver_gap": None}
    if result.x is not None:
        requested = {w: float(result.x[i]) for w, i in q.items()}
        realized, R, FOPT, FWIT = evaluate(requested)
        out.update(requested=requested, realized=realized, R=R, FOPT=FOPT, FWIT=FWIT,
                   solver_gap=float(getattr(result, "mip_gap", math.nan)))
        if regimes:
            out["regimes"] = {w: int(round(result.x[i])) for w, i in regimes.items()}
        # Check the MILP representation against direct public-function evaluation.
        f = DATA["layer2"]["FOPT"]["coefficients"]
        model_fopt = f["intercept"] - 4 * sum(f[f"r{k}"] for k in range(1, 9)) - 1000 * result.fun
        if (any(abs(realized[w] - result.x[r[w]]) > 1e-5 for w in WELLS)
                or abs(FOPT - model_fopt) > 1e-4 or FWIT > epsilon + 1e-5):
            out["status"] = "error"
            out["error"] = "Returned solution failed direct function validation"
    else:
        out["message"] = str(result.message)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epsilon", required=True, type=float)
    ap.add_argument("--output", required=True, type=Path)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error("epsilon must be finite")
    try:
        output = solve(args.epsilon)
    except Exception as exc:
        output = {"status": "error", "epsilon_FWIT": args.epsilon, "requested": None,
                  "realized": None, "R": None, "FOPT": None, "FWIT": None,
                  "solver_gap": None, "error": str(exc)}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
