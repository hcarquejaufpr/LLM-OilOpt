#!/usr/bin/env python3
"""Exact MILP representation of the public P2 v3 problem."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


HERE = Path(__file__).resolve().parent
PUBLIC = HERE / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lo, self.hi, self.integrality = [], [], [], []
        self.rows, self.lower, self.upper = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lo.append(lo)
        self.hi.append(hi)
        self.integrality.append(int(binary))
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.lower.append(lo)
        self.upper.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, label, x, nodes, values):
        """One active segment, with a local interpolation coordinate."""
        assert len(nodes) == len(values) and len(nodes) >= 2
        assert all(a < b for a, b in zip(nodes, nodes[1:]))
        y = self.var(label)
        seg = [self.var(f"{label}.segment.{j}", 0, 1, True)
               for j in range(len(nodes) - 1)]
        t = [self.var(f"{label}.position.{j}", 0, 1)
             for j in range(len(nodes) - 1)]
        self.eq({k: 1 for k in seg}, 1)
        for s, u in zip(seg, t):
            self.row({u: 1, s: -1}, hi=0)
        xrow, yrow = {x: 1}, {y: 1}
        for j, (s, u) in enumerate(zip(seg, t)):
            xrow[s] = -nodes[j]
            xrow[u] = -(nodes[j + 1] - nodes[j])
            yrow[s] = -values[j]
            yrow[u] = -(values[j + 1] - values[j])
        self.eq(xrow, 0)
        self.eq(yrow, 0)
        return y

    def matrices(self):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                ii.append(i); jj.append(j); vv.append(v)
        a = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        return Bounds(self.lo, self.hi), LinearConstraint(a, self.lower, self.upper)


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    domains = {**{w: [v, v] for w, v in p["decision_variables"]["fixed"].items()},
               **p["decision_variables"]["domains"]}
    q = {w: m.var(f"q.{w}", *domains[w]) for w in wells}
    m.row({q[w]: 1 for w in wells}, hi=p["decision_variables"]["capacity_requested"])

    ext = p.get("experimental_extension")
    regimes = {}
    if ext:
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            low, high = domains[w]
            y = m.var(f"regime.{w}", 0, 1, True)
            regimes[w] = y
            # y=0 implies q<=threshold; y=1 implies q>=threshold.
            m.row({q[w]: 1, y: -(high - threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold - low)}, lo=low)
        m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
        m.row({regimes[w]: 1 for w in ext["wells"]}, hi=ext["max_high_regimes"])

    Q = m.var("Q")
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    pwls = p["pwl_functions"]
    own3sq = m.pwl("own2_INJECT3", own3, **{k: pwls["own2_INJECT3"][k] for k in ("nodes", "values")})
    Qsq = m.pwl("Q2", Q, pwls["Q2"]["nodes"], pwls["Q2"]["values"])

    r = {}
    for w in wells:
        dcoef = p["layer1_deficit_models"][w]
        if not dcoef:
            r[w] = q[w]
            continue
        d = m.var(f"deficit.{w}")
        expr = {d: 1}
        rhs = dcoef.get("intercept", 0)
        if "Q" in dcoef:
            expr[Q] = -dcoef["Q"]
        if "own" in dcoef:
            expr[q[w]] = -dcoef["own"] / 20
            rhs -= 4 * dcoef["own"]
        if "own2" in dcoef:
            expr[own3sq] = -dcoef["own2"]
        if "Q2" in dcoef:
            expr[Qsq] = -dcoef["Q2"]
        m.eq(expr, rhs)

        # The supplied bound U is below the smallest q on every affected well.
        # Thus clip(d,0,q)=max(d,0) throughout the original feasible domain.
        L, U = p["deficit_bounds"][w]
        assert U < domains[w][0], f"cannot eliminate upper clipping branch for {w}"
        margin = 1e-7  # protects rounded published bound endpoints
        L -= margin; U += margin
        c = m.var(f"clipped_deficit.{w}", 0)
        z = m.var(f"positive_deficit.{w}", 0, 1, True)
        m.row({c: 1, z: -U}, hi=0)
        m.row({c: 1, d: -1, z: -L}, hi=-L)
        m.row({c: 1, d: -1}, lo=0)
        rv = m.var(f"r.{w}")
        m.eq({rv: 1, q[w]: -1, c: 1}, 0)
        r[w] = rv

    Z = m.var("Z")
    m.eq({Z: 20, **{r[w]: -1 for w in wells}}, -600)
    Zsq = m.pwl("Z2", Z, pwls["Z2"]["nodes"], pwls["Z2"]["values"])
    fopt = m.var("FOPT")
    fcoef = p["layer2"]["FOPT"]["coefficients"]
    frow = {fopt: 1, Zsq: -fcoef["Z2"]}
    frhs = fcoef["intercept"]
    for i, w in enumerate(wells, 1):
        beta = fcoef[f"r{i}"]
        frow[r[w]] = frow.get(r[w], 0) - beta / 20
        frhs -= 4 * beta
    m.eq(frow, frhs)
    fwit = m.var("FWIT")
    wcoef = p["layer2"]["FWIT"]["coefficients"]
    m.eq({fwit: 1, Z: -wcoef["Z"]}, wcoef["intercept"])
    m.row({fwit: 1}, hi=epsilon)
    return m, q, r, regimes, fopt, fwit


def evaluate_public(p, requested):
    """Independent direct evaluation of the published interpolation and clip."""
    def interpolate(name, x):
        f = p["pwl_functions"][name]
        nodes, vals = f["nodes"], f["values"]
        for j in range(len(nodes) - 1):
            if nodes[j] - 1e-7 <= x <= nodes[j + 1] + 1e-7:
                return vals[j] + (vals[j + 1] - vals[j]) * (x - nodes[j]) / (nodes[j + 1] - nodes[j])
        raise ValueError(f"{name} argument outside published interpolation domain: {x}")
    Q = (sum(requested.values()) - 600) / 20
    deficits = {}
    for w in p["wells"]:
        cf = p["layer1_deficit_models"][w]
        own = (requested[w] - 80) / 20
        deficits[w] = (cf.get("intercept", 0) + cf.get("Q", 0) * Q
                       + cf.get("own", 0) * own
                       + cf.get("own2", 0) * (interpolate("own2_INJECT3", own) if "own2" in cf else 0)
                       + cf.get("Q2", 0) * (interpolate("Q2", Q) if "Q2" in cf else 0))
    realized = {w: requested[w] - min(max(deficits[w], 0), requested[w]) for w in p["wells"]}
    R = sum(realized.values())
    Z = (R - 600) / 20
    cf = p["layer2"]["FOPT"]["coefficients"]
    fopt = cf["intercept"] + sum(cf[f"r{i}"] * (realized[w] - 80) / 20
                                     for i, w in enumerate(p["wells"], 1)) + cf["Z2"] * interpolate("Z2", Z)
    wc = p["layer2"]["FWIT"]["coefficients"]
    fwit = wc["intercept"] + wc["Z"] * Z
    return realized, R, fopt, fwit


def solve(epsilon):
    p = json.loads(PUBLIC.read_text())
    m, q, r, regimes, fopt, fwit = build(p, epsilon)
    c = np.zeros(len(m.names)); c[fopt] = -1 / 1e6
    bounds, constraints = m.matrices()
    result = milp(c, integrality=m.integrality, bounds=bounds, constraints=constraints,
                  options={"mip_rel_gap": 1e-9, "time_limit": 120})
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(result.status, "error")
    out = {"status": status, "epsilon_FWIT": epsilon, "requested": None,
           "realized": None, "R": None, "FOPT": None, "FWIT": None,
           "solver_gap": None}
    if regimes:
        out["regimes"] = None
    if result.x is not None:
        requested = {w: float(result.x[j]) for w, j in q.items()}
        realized, R, FOPT, FWIT = evaluate_public(p, requested)
        out.update(requested=requested, realized=realized, R=R, FOPT=FOPT, FWIT=FWIT,
                   solver_gap=float(result.mip_gap) if result.mip_gap is not None else None)
        if regimes:
            out["regimes"] = {w: int(round(result.x[j])) for w, j in regimes.items()}
        out["verification"] = {
            "objective_absolute_residual": abs(FOPT - result.x[fopt]),
            "fwit_absolute_residual": abs(FWIT - result.x[fwit]),
            "epsilon_excess": max(0, FWIT - epsilon),
        }
        if (out["verification"]["objective_absolute_residual"] > 1e-3
                or out["verification"]["fwit_absolute_residual"] > 1e-3
                or out["verification"]["epsilon_excess"] > 1e-3):
            out["status"] = "verification_error"
    out["solver_message"] = result.message
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    try:
        out = solve(args.epsilon)
    except Exception as exc:
        out = {"status": "error", "epsilon_FWIT": args.epsilon, "requested": None,
               "realized": None, "R": None, "FOPT": None, "FWIT": None,
               "solver_gap": None, "regimes": None, "error": str(exc)}
    args.output.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main()
