#!/usr/bin/env python3
"""Exact MILP for the public P2 instance. Requires scipy and numpy."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "shared/problema_p2_public.json").read_text())
WELLS = DATA["wells"]


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer = [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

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

    def eq(self, terms, rhs=0.0):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, nodes, values):
        assert len(nodes) == len(values) and len(nodes) >= 2
        assert all(a < b for a, b in zip(nodes, nodes[1:]))
        y = self.var(name + "_value")
        lam = [self.var(name + "_lambda_" + str(j), lo=0.0) for j in range(len(nodes))]
        seg = [self.var(name + "_segment_" + str(j), binary=True) for j in range(len(nodes) - 1)]
        self.eq({j: 1.0 for j in lam}, 1.0)
        self.eq({j: 1.0 for j in seg}, 1.0)
        self.eq({x: 1.0, **{j: -v for j, v in zip(lam, nodes)}})
        self.eq({y: 1.0, **{j: -v for j, v in zip(lam, values)}})
        for j, lj in enumerate(lam):
            terms = {lj: 1.0}
            if j > 0:
                terms[seg[j - 1]] = -1.0
            if j < len(seg):
                terms[seg[j]] = -1.0
            self.row(terms, hi=0.0)
        return y

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, val in row.items():
                if val:
                    rr.append(i)
                    cc.append(j)
                    vv.append(val)
        A = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsc()
        c = np.zeros(len(self.names))
        c[objective] = -1.0
        result = milp(c, integrality=np.array(self.integer),
                      bounds=Bounds(self.lb, self.ub),
                      constraints=LinearConstraint(A, self.row_lb, self.row_ub),
                      options={"mip_rel_gap": 1e-9})
        return result


def build(epsilon):
    m = Model()
    domains = DATA["decision_variables"]["domains"]
    q = {}
    for w in WELLS:
        if w in DATA["decision_variables"]["fixed"]:
            v = DATA["decision_variables"]["fixed"][w]
            q[w] = m.var("q_" + w, v, v)
        else:
            q[w] = m.var("q_" + w, *domains[w])
    m.row({j: 1.0 for j in q.values()}, hi=DATA["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20.0, **{j: -1.0 for j in q.values()}}, -600.0)
    own3 = m.var("own_INJECT3")
    m.eq({own3: 20.0, q["INJECT3"]: -1.0}, -80.0)
    own3sq = m.pwl("own2_INJECT3", own3, **{
        "nodes": DATA["pwl_functions"]["own2_INJECT3"]["nodes"],
        "values": DATA["pwl_functions"]["own2_INJECT3"]["values"]})
    Qsq = m.pwl("Q2", Q, **{
        "nodes": DATA["pwl_functions"]["Q2"]["nodes"],
        "values": DATA["pwl_functions"]["Q2"]["values"]})
    r, regimes = {}, {}
    for w in WELLS:
        co = DATA["layer1_deficit_models"][w]
        if not co:
            r[w] = m.var("r_" + w)
            m.eq({r[w]: 1.0, q[w]: -1.0})
            continue
        d = m.var("deficit_" + w)
        terms = {d: 1.0, Q: -co.get("Q", 0.0)}
        if "own" in co:
            # own_i = (q_i - 80)/20, substituted into the affine equation.
            terms[q[w]] = -co["own"] / 20.0
            constant = co["intercept"] - 4.0 * co["own"]
        else:
            constant = co["intercept"]
        if "own2" in co:
            terms[own3sq] = -co["own2"]
        if "Q2" in co:
            terms[Qsq] = -co["Q2"]
        m.eq(terms, constant)
        L, U = DATA["deficit_bounds"][w]
        qmin = DATA["decision_variables"]["fixed"].get(w, domains.get(w, [None])[0])
        if not (L < 0 < U < qmin):
            raise ValueError("Invalid clipping Big-M certificate for " + w)
        t = m.var("clipped_deficit_" + w, lo=0.0)
        b = m.var("regime_" + w, binary=True)
        regimes[w] = b
        # t=max(d,0). Since U<q_min, this is exactly clip(d,0,q).
        m.row({t: 1.0, d: -1.0}, lo=0.0)
        m.row({t: 1.0, b: -U}, hi=0.0)
        m.row({t: 1.0, d: -1.0, b: -L}, hi=-L)
        r[w] = m.var("r_" + w)
        m.eq({r[w]: 1.0, q[w]: -1.0, t: 1.0})
    Z = m.var("Z")
    m.eq({Z: 20.0, **{j: -1.0 for j in r.values()}}, -600.0)
    Zsq = m.pwl("Z2", Z, **{
        "nodes": DATA["pwl_functions"]["Z2"]["nodes"],
        "values": DATA["pwl_functions"]["Z2"]["values"]})
    fopt = m.var("FOPT")
    fc = DATA["layer2"]["FOPT"]["coefficients"]
    terms = {fopt: 1.0, Zsq: -fc["Z2"]}
    offset = fc["intercept"]
    for i, w in enumerate(WELLS, 1):
        beta = fc["r" + str(i)]
        terms[r[w]] = -beta / 20.0
        offset -= 4.0 * beta
    m.eq(terms, offset)
    fwit = m.var("FWIT")
    wc = DATA["layer2"]["FWIT"]["coefficients"]
    m.eq({fwit: 1.0, Z: -wc["Z"]}, wc["intercept"])
    m.row({fwit: 1.0}, hi=epsilon)
    return m, q, r, regimes, fopt, fwit


def interpolate(x, key):
    p = DATA["pwl_functions"][key]
    nodes, vals = p["nodes"], p["values"]
    if x < nodes[0] - 1e-7 or x > nodes[-1] + 1e-7:
        raise ValueError("PWL argument outside public nodes: " + key)
    for j in range(len(nodes) - 1):
        if x <= nodes[j + 1] + 1e-10:
            a = (x - nodes[j]) / (nodes[j + 1] - nodes[j])
            return vals[j] + a * (vals[j + 1] - vals[j])
    return vals[-1]


def evaluate(q):
    Q = (sum(q.values()) - 600.0) / 20.0
    r = {}
    for w in WELLS:
        co = DATA["layer1_deficit_models"][w]
        own = (q[w] - 80.0) / 20.0
        d = (co.get("intercept", 0.0) + co.get("own", 0.0) * own
             + co.get("Q", 0.0) * Q
             + co.get("own2", 0.0) * (interpolate(own, "own2_INJECT3") if "own2" in co else 0.0)
             + co.get("Q2", 0.0) * (interpolate(Q, "Q2") if "Q2" in co else 0.0))
        r[w] = q[w] - min(max(d, 0.0), q[w])
    R = sum(r.values())
    Z = (R - 600.0) / 20.0
    fc = DATA["layer2"]["FOPT"]["coefficients"]
    FOPT = (fc["intercept"] + sum(fc["r" + str(i)] * ((r[w] - 80.0) / 20.0)
                                    for i, w in enumerate(WELLS, 1))
            + fc["Z2"] * interpolate(Z, "Z2"))
    wc = DATA["layer2"]["FWIT"]["coefficients"]
    FWIT = wc["intercept"] + wc["Z"] * Z
    return r, R, FOPT, FWIT


def run(epsilon):
    if not math.isfinite(epsilon):
        raise ValueError("epsilon must be finite")
    m, qidx, ridx, bidx, fidx, widx = build(epsilon)
    result = m.solve(fidx)
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(result.status, "error")
    output = {"status": status, "epsilon_FWIT": epsilon,
              "requested": None, "realized": None, "R": None,
              "FOPT": None, "FWIT": None, "solver_gap": None}
    if result.x is None:
        output["message"] = result.message
        return output
    q = {w: float(result.x[j]) for w, j in qidx.items()}
    r, R, FOPT, FWIT = evaluate(q)
    output.update(requested=q, realized=r, R=R, FOPT=FOPT, FWIT=FWIT,
                  solver_gap=float(result.mip_gap) if hasattr(result, "mip_gap") else None,
                  regimes={w: int(round(result.x[bidx[w]])) if w in bidx else 0 for w in WELLS})
    if (max(abs(r[w] - result.x[ridx[w]]) for w in WELLS) > 1e-5
            or abs(FOPT - result.x[fidx]) > 1e-4
            or abs(FWIT - result.x[widx]) > 1e-4
            or FWIT > epsilon + 1e-4):
        raise RuntimeError("MILP solution fails independent public-function evaluation")
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        answer = run(args.epsilon)
    except Exception as exc:
        answer = {"status": "error", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "message": str(exc)}
    args.output.write_text(json.dumps(answer, indent=2, allow_nan=False) + "\n")
    if answer["status"] not in ("optimal", "infeasible"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
