#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 problem (SciPy/HiGHS)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "shared/problema_p2_public.json").read_text())
WELLS = DATA["wells"]


class Builder:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []
        self.obj = {}

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lo)
        self.ub.append(1 if binary else hi)
        self.integrality.append(int(binary))
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({i: v for i, v in terms.items() if v})
        self.row_lb.append(lo)
        self.row_ub.append(hi)

    def equal(self, terms, rhs=0):
        self.row(terms, rhs, rhs)

    def pwl(self, key, argument):
        p = DATA["pwl_functions"][key]
        xs, vs = p["nodes"], p["values"]
        n = len(xs) - 1
        segments = [self.var(f"{key}_segment_{s}", binary=True) for s in range(n)]
        fractions = [self.var(f"{key}_fraction_{s}", 0, 1) for s in range(n)]
        value = self.var(key)
        self.equal({s: 1 for s in segments}, 1)
        for f, s in zip(fractions, segments):
            self.row({f: 1, s: -1}, hi=0)
        xrow = {argument: 1}
        vrow = {value: 1}
        for j in range(n):
            xrow[segments[j]] = -xs[j]
            xrow[fractions[j]] = -(xs[j + 1] - xs[j])
            vrow[segments[j]] = -vs[j]
            vrow[fractions[j]] = -(vs[j + 1] - vs[j])
        self.equal(xrow)
        self.equal(vrow)
        return value

    def solve(self):
        a = lil_matrix((len(self.rows), len(self.names)))
        for k, row in enumerate(self.rows):
            for i, v in row.items():
                a[k, i] = v
        c = np.zeros(len(self.names))
        for i, v in self.obj.items():
            c[i] = -v
        result = milp(c, integrality=np.array(self.integrality),
                      bounds=Bounds(self.lb, self.ub),
                      constraints=LinearConstraint(a.tocsr(), self.row_lb, self.row_ub),
                      options={"mip_rel_gap": 1e-9})
        return result


def build(epsilon):
    b = Builder()
    domains = DATA["decision_variables"]["domains"]
    q = {}
    for w in WELLS:
        if w in DATA["decision_variables"]["fixed"]:
            fixed = DATA["decision_variables"]["fixed"][w]
            q[w] = b.var("q_" + w, fixed, fixed)
        else:
            lo, hi = domains[w]
            q[w] = b.var("q_" + w, lo, hi)
    b.row({q[w]: 1 for w in WELLS}, hi=DATA["decision_variables"]["capacity_requested"])
    Q = b.var("Q")
    b.equal({Q: 20, **{q[w]: -1 for w in WELLS}}, -600)
    q2 = b.pwl("Q2", Q)

    own3 = b.var("own_INJECT3")
    b.equal({own3: 20, q["INJECT3"]: -1}, -80)
    own3sq = b.pwl("own2_INJECT3", own3)

    r = {}
    for w in WELLS:
        d = b.var("deficit_" + w)  # No auxiliary deficit bound imposed.
        row = {d: 1}
        coeff = DATA["layer1_deficit_models"][w]
        if "Q" in coeff:
            row[Q] = -coeff["Q"]
        if "Q2" in coeff:
            row[q2] = -coeff["Q2"]
        if "own" in coeff:
            row[q[w]] = -coeff["own"] / 20
        if "own2" in coeff:
            row[own3sq] = -coeff["own2"]
        b.equal(row, coeff.get("intercept", 0) - coeff.get("own", 0) * 4)

        # Public bounds prove d < q throughout the original feasible set.
        # Thus clip(d, 0, q) = max(d, 0). The binary encodes its graph.
        lower, upper = DATA["deficit_bounds"][w]
        if upper >= min(DATA["decision_variables"]["domains"].get(w, [79.5])):
            raise ValueError("Public bounds do not prove upper clipping inactive")
        if lower == upper == 0:
            c = b.var("clipped_" + w, 0, 0)
        else:
            c = b.var("clipped_" + w, 0)
            z = b.var("positive_deficit_" + w, binary=True)
            # A small outward rounding margin protects printed bounds.
            L, U = lower - 1e-7, max(upper, 0) + 1e-7
            b.row({c: 1, d: -1}, lo=0)
            b.row({c: 1, d: -1, z: -L}, hi=-L)
            b.row({c: 1, z: -U}, hi=0)
        r[w] = b.var("r_" + w)  # No auxiliary realized bound imposed.
        b.equal({r[w]: 1, q[w]: -1, c: 1})

    regimes = {}
    ext = DATA.get("experimental_extension")
    if ext:
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            lo, hi = domains[w]
            y = b.var("regime_" + w, binary=True)
            regimes[w] = y
            # y=0 -> q<=threshold; y=1 -> q>=threshold.
            b.row({q[w]: 1, y: -(hi - threshold)}, hi=threshold)
            b.row({q[w]: 1, y: -(threshold - lo)}, lo=lo)
        b.row({regimes[w]: 1 for w in regimes}, hi=ext["max_high_regimes"])
        b.row({q[w]: 1 for w in regimes}, hi=ext["group_capacity"])

    Z = b.var("Z")
    b.equal({Z: 20, **{r[w]: -1 for w in WELLS}}, -600)
    z2 = b.pwl("Z2", Z)
    fopt = b.var("FOPT")
    fc = DATA["layer2"]["FOPT"]["coefficients"]
    frow = {fopt: 1, z2: -fc["Z2"]}
    for i, w in enumerate(WELLS, 1):
        frow[r[w]] = -fc[f"r{i}"] / 20
    b.equal(frow, fc["intercept"] - 4 * sum(fc[f"r{i}"] for i in range(1, 9)))
    fwit = b.var("FWIT")
    wc = DATA["layer2"]["FWIT"]["coefficients"]
    b.equal({fwit: 1, Z: -wc["Z"]}, wc["intercept"])
    b.row({fwit: 1}, hi=epsilon)
    b.obj[fopt] = 1
    return b, q, r, regimes


def interpolate(key, x):
    p = DATA["pwl_functions"][key]
    xs, ys = p["nodes"], p["values"]
    if x < xs[0] - 1e-6 or x > xs[-1] + 1e-6:
        raise ValueError(f"{key} argument outside public nodes: {x}")
    for i in range(len(xs) - 1):
        if x <= xs[i + 1] + 1e-9:
            t = (x - xs[i]) / (xs[i + 1] - xs[i])
            return ys[i] + t * (ys[i + 1] - ys[i])
    return ys[-1]


def verify(requested, realized, epsilon, regimes):
    for w in WELLS:
        if w in DATA["decision_variables"]["fixed"]:
            lo = hi = DATA["decision_variables"]["fixed"][w]
        else:
            lo, hi = DATA["decision_variables"]["domains"][w]
        if requested[w] < lo - 1e-6 or requested[w] > hi + 1e-6:
            raise ValueError(f"Requested domain violation for {w}")
    Q = (sum(requested.values()) - 600) / 20
    own3 = (requested["INJECT3"] - 80) / 20
    deficits = {}
    for w in WELLS:
        p = DATA["layer1_deficit_models"][w]
        own = (requested[w] - 80) / 20
        deficits[w] = (p.get("intercept", 0) + p.get("own", 0) * own
                       + p.get("Q", 0) * Q
                       + p.get("own2", 0) * interpolate("own2_INJECT3", own3)
                       + p.get("Q2", 0) * interpolate("Q2", Q))
        expected = requested[w] - min(max(deficits[w], 0), requested[w])
        if abs(expected - realized[w]) > 2e-5:
            raise ValueError(f"Realized rate mismatch for {w}: {expected}, {realized[w]}")
    Z = (sum(realized.values()) - 600) / 20
    fc = DATA["layer2"]["FOPT"]["coefficients"]
    fopt = fc["intercept"] + sum(fc[f"r{i}"] * (realized[w] - 80) / 20
                                   for i, w in enumerate(WELLS, 1)) + fc["Z2"] * interpolate("Z2", Z)
    wc = DATA["layer2"]["FWIT"]["coefficients"]
    fwit = wc["intercept"] + wc["Z"] * Z
    if sum(requested.values()) > DATA["decision_variables"]["capacity_requested"] + 1e-5:
        raise ValueError("Requested capacity violation")
    if fwit > epsilon + 2e-4:
        raise ValueError("FWIT threshold violation")
    if regimes:
        ext = DATA["experimental_extension"]
        if sum(regimes.values()) > ext["max_high_regimes"]:
            raise ValueError("High regime count violation")
        if sum(requested[w] for w in regimes) > ext["group_capacity"] + 1e-5:
            raise ValueError("Group capacity violation")
        for w, y in regimes.items():
            if y == 0 and requested[w] > ext["regime_threshold"] + 1e-5:
                raise ValueError("Low regime violation")
            if y == 1 and requested[w] < ext["regime_threshold"] - 1e-5:
                raise ValueError("High regime violation")
    return fopt, fwit, deficits


def run(epsilon):
    out = {"status": None, "epsilon_FWIT": epsilon, "requested": None,
           "realized": None, "R": None, "FOPT": None, "FWIT": None,
           "solver_gap": None}
    if DATA.get("experimental_extension"):
        out["regimes"] = None
    try:
        b, q, r, regimes = build(epsilon)
        sol = b.solve()
        out["status"] = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded"}.get(sol.status, "error")
        out["solver_message"] = sol.message
        if sol.x is not None:
            requested = {w: float(sol.x[q[w]]) for w in WELLS}
            realized = {w: float(sol.x[r[w]]) for w in WELLS}
            ry = {w: int(round(sol.x[i])) for w, i in regimes.items()}
            fopt, fwit, deficits = verify(requested, realized, epsilon, ry)
            if abs(fopt - sol.x[b.names.index("FOPT")]) > 2e-5:
                raise ValueError("FOPT formula mismatch")
            if abs(fwit - sol.x[b.names.index("FWIT")]) > 2e-5:
                raise ValueError("FWIT formula mismatch")
            out.update(requested=requested, realized=realized,
                       R=sum(realized.values()), FOPT=fopt, FWIT=fwit,
                       solver_gap=float(sol.mip_gap) if sol.mip_gap is not None else None)
            if regimes:
                out["regimes"] = ry
            out["verification"] = {"direct_formula": True, "deficits": deficits,
                                   "milp_FOPT": float(sol.x[b.names.index("FOPT")]),
                                   "milp_FWIT": float(sol.x[b.names.index("FWIT")])}
        return out
    except Exception as exc:
        out["status"] = "error"
        out["error"] = f"{type(exc).__name__}: {exc}"
        return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        raise SystemExit("epsilon must be finite")
    result = run(args.epsilon)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(result["status"])


if __name__ == "__main__":
    main()
