#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 v3 problem."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


SOURCE = Path(__file__).resolve().parent / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lo, self.hi, self.integer, self.obj = [], [], [], [], []
        self.rows, self.rlo, self.rhi = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        j = len(self.names)
        self.names.append(name)
        self.lo.append(0.0 if binary else lo)
        self.hi.append(1.0 if binary else hi)
        self.integer.append(int(binary))
        self.obj.append(0.0)
        return j

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.rlo.append(lo)
        self.rhi.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def solve(self):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                ii.append(i)
                jj.append(j)
                vv.append(v)
        a = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.array(self.obj), integrality=np.array(self.integer),
                    bounds=Bounds(self.lo, self.hi),
                    constraints=LinearConstraint(a, self.rlo, self.rhi),
                    options={"mip_rel_gap": 1e-9})


def lin(m, name, terms, constant=0.0):
    z = m.var(name)
    row = {z: 1.0}
    for j, c in terms.items():
        row[j] = row.get(j, 0.0) - c
    m.eq(row, constant)
    return z


def pwl(m, name, x, nodes, values):
    """Exact graph: one active segment, with its local interpolation fraction."""
    if len(nodes) != len(values) or len(nodes) < 2 or any(b <= a for a, b in zip(nodes, nodes[1:])):
        raise ValueError("Invalid public PWL nodes")
    y = m.var(name)
    b = [m.var(f"{name}_segment_{k}", binary=True) for k in range(len(nodes) - 1)]
    t = [m.var(f"{name}_fraction_{k}", lo=0, hi=1) for k in range(len(b))]
    m.eq({j: 1 for j in b}, 1)
    for bj, tj in zip(b, t):
        m.row({tj: 1, bj: -1}, hi=0)
    xr = {x: 1}
    yr = {y: 1}
    for k, (bj, tj) in enumerate(zip(b, t)):
        xr[bj] = -nodes[k]
        xr[tj] = -(nodes[k + 1] - nodes[k])
        yr[bj] = -values[k]
        yr[tj] = -(values[k + 1] - values[k])
    m.eq(xr, 0)
    m.eq(yr, 0)
    return y


def clipped(m, name, q, d, lower, upper):
    """c=max(0,d), exact here because the valid upper deficit is below min(q)."""
    c = m.var(f"clip_{name}", lo=0)
    b = m.var(f"positive_deficit_{name}", binary=True)
    m.row({c: 1, d: -1}, lo=0)
    m.row({c: 1, d: -1, b: -lower}, hi=-lower)
    m.row({c: 1, b: -upper}, hi=0)
    return c


def interpolate(x, nodes, values):
    if x < nodes[0] - 1e-8 or x > nodes[-1] + 1e-8:
        raise ValueError("PWL argument outside public nodes")
    for k in range(len(nodes) - 1):
        if x <= nodes[k + 1] + 1e-10:
            return values[k] + (values[k + 1] - values[k]) * (x - nodes[k]) / (nodes[k + 1] - nodes[k])
    raise ValueError("PWL interpolation failed")


def direct_values(p, requested):
    wells = p["wells"]
    qtotal = sum(requested.values())
    Q = (qtotal - 600) / 20
    f = p["pwl_functions"]
    def P(name, arg):
        return interpolate(arg, f[name]["nodes"], f[name]["values"])
    realized = {}
    for w in wells:
        c = p["layer1_deficit_models"][w]
        own = (requested[w] - 80) / 20
        d = c.get("intercept", 0) + c.get("own", 0) * own + c.get("Q", 0) * Q
        if "own2" in c:
            d += c["own2"] * P("own2_INJECT3", own)
        if "Q2" in c:
            d += c["Q2"] * P("Q2", Q)
        realized[w] = requested[w] - min(max(d, 0), requested[w])
    R = sum(realized.values())
    Z = (R - 600) / 20
    cf = p["layer2"]["FOPT"]["coefficients"]
    FOPT = cf["intercept"] + sum(cf[f"r{i}"] * (realized[w] - 80) / 20 for i, w in enumerate(wells, 1)) + cf["Z2"] * P("Z2", Z)
    cw = p["layer2"]["FWIT"]["coefficients"]
    FWIT = cw["intercept"] + cw["Z"] * Z
    return realized, R, FOPT, FWIT


def run(epsilon):
    if not math.isfinite(epsilon):
        raise ValueError("epsilon must be finite")
    p = json.loads(SOURCE.read_text())
    m = Model()
    wells = p["wells"]
    q = {}
    for w in wells:
        if w in p["decision_variables"]["fixed"]:
            v = p["decision_variables"]["fixed"][w]
            q[w] = m.var(f"q_{w}", lo=v, hi=v)
        else:
            lb, ub = p["decision_variables"]["domains"][w]
            q[w] = m.var(f"q_{w}", lo=lb, hi=ub)
    qsum = lin(m, "requested_total", {j: 1 for j in q.values()})
    m.row({qsum: 1}, hi=p["decision_variables"]["capacity_requested"])
    Q = lin(m, "Q", {qsum: 1 / 20}, -30)
    own3 = lin(m, "own_INJECT3", {q["INJECT3"]: 1 / 20}, -4)
    own2 = pwl(m, "own2_INJECT3", own3, **{k: p["pwl_functions"]["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = pwl(m, "Q2", Q, **{k: p["pwl_functions"]["Q2"][k] for k in ("nodes", "values")})
    r = {}
    for w in wells:
        c = p["layer1_deficit_models"][w]
        if not c:
            r[w] = lin(m, f"r_{w}", {q[w]: 1})
            continue
        terms = {Q: c.get("Q", 0)}
        const = c.get("intercept", 0)
        if "own" in c:
            terms[q[w]] = c["own"] / 20
            const -= 4 * c["own"]
        if "own2" in c:
            terms[own2] = c["own2"]
        if "Q2" in c:
            terms[Q2] = c["Q2"]
        d = lin(m, f"deficit_{w}", terms, const)
        lb, ub = p["deficit_bounds"][w]
        qmin = p["decision_variables"]["fixed"].get(w, p["decision_variables"]["domains"].get(w, [None])[0])
        if ub >= qmin:
            raise ValueError(f"Public deficit bound does not establish inactive upper clip for {w}")
        cl = clipped(m, w, q[w], d, lb, ub)
        r[w] = lin(m, f"r_{w}", {q[w]: 1, cl: -1})
    R = lin(m, "R", {j: 1 for j in r.values()})
    Z = lin(m, "Z", {R: 1 / 20}, -30)
    Z2 = pwl(m, "Z2", Z, **{k: p["pwl_functions"]["Z2"][k] for k in ("nodes", "values")})
    cf = p["layer2"]["FOPT"]["coefficients"]
    fterms = {r[w]: cf[f"r{i}"] / 20 for i, w in enumerate(wells, 1)}
    fterms[Z2] = cf["Z2"]
    FOPT = lin(m, "FOPT", fterms, cf["intercept"] - 4 * sum(cf[f"r{i}"] for i in range(1, 9)))
    cw = p["layer2"]["FWIT"]["coefficients"]
    FWIT = lin(m, "FWIT", {Z: cw["Z"]}, cw["intercept"])
    m.row({FWIT: 1}, hi=epsilon)
    extension = p.get("experimental_extension")
    regimes = {}
    if extension:
        threshold = extension["regime_threshold"]
        for w in extension["wells"]:
            y = m.var(f"regime_{w}", binary=True)
            regimes[w] = y
            lb, ub = p["decision_variables"]["domains"][w]
            m.row({q[w]: 1, y: -(ub - threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold - lb)}, lo=lb)
        m.row({q[w]: 1 for w in extension["wells"]}, hi=extension["group_capacity"])
        m.row({y: 1 for y in regimes.values()}, hi=extension["max_high_regimes"])
    m.obj[FOPT] = -1
    result = m.solve()
    statuses = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "solver_error"}
    output = {"status": statuses.get(result.status, "solver_error"), "epsilon_FWIT": epsilon,
              "requested": None, "realized": None, "R": None, "FOPT": None,
              "FWIT": None, "solver_gap": None}
    if extension:
        output["regimes"] = None
    if result.x is None:
        return output
    x = result.x
    requested = {w: float(x[j]) for w, j in q.items()}
    realized, rtotal, fopt, fwit = direct_values(p, requested)
    gap = getattr(result, "mip_gap", None)
    gap = float(gap) if gap is not None and math.isfinite(gap) else None
    output.update(requested=requested, realized=realized, R=rtotal, FOPT=fopt,
                  FWIT=fwit, solver_gap=gap)
    if extension:
        output["regimes"] = {w: int(round(x[j])) for w, j in regimes.items()}
    if (abs(fopt - x[FOPT]) > 1e-5 or abs(fwit - x[FWIT]) > 1e-5
            or fwit > epsilon + 1e-5):
        output["status"] = "validation_error"
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    safe_epsilon = args.epsilon if math.isfinite(args.epsilon) else None
    try:
        result = run(args.epsilon)
    except Exception as exc:
        result = {"status": "error", "epsilon_FWIT": safe_epsilon,
                  "requested": None, "realized": None, "R": None, "FOPT": None,
                  "FWIT": None, "solver_gap": None, "regimes": None,
                  "error": f"{type(exc).__name__}: {exc}"}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if result["status"] not in ("optimal", "infeasible"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
