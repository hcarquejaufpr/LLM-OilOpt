#!/usr/bin/env python3
"""Exact MILP for the public P2 problem. Requires SciPy with scipy.optimize.milp."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix


HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "shared" / "problema_p2_public.json").read_text())


class Model:
    def __init__(self):
        self.names, self.lo, self.hi, self.integer = [], [], [], []
        self.rows, self.row_lo, self.row_hi = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lo.append(0.0 if binary else lo)
        self.hi.append(1.0 if binary else hi)
        self.integer.append(int(binary))
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append(terms)
        self.row_lo.append(lo)
        self.row_hi.append(hi)

    def equal(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, label, x, nodes, values):
        """One selected segment and its endpoint weights: exact graph interpolation."""
        assert len(nodes) == len(values) and len(nodes) >= 2
        assert all(b > a for a, b in zip(nodes, nodes[1:]))
        y = self.var(label)
        segments = []
        weights = []
        for j in range(len(nodes) - 1):
            s = self.var(f"{label}.s{j}", binary=True)
            a = self.var(f"{label}.a{j}", lo=0)
            b = self.var(f"{label}.b{j}", lo=0)
            self.equal({a: 1, b: 1, s: -1}, 0)
            segments.append(s)
            weights.append((a, b))
        self.equal({s: 1 for s in segments}, 1)
        xr = {x: 1}
        yr = {y: 1}
        for j, (a, b) in enumerate(weights):
            xr[a], xr[b] = -nodes[j], -nodes[j + 1]
            yr[a], yr[b] = -values[j], -values[j + 1]
        self.equal(xr, 0)
        self.equal(yr, 0)
        return y

    def arrays(self):
        a = lil_matrix((len(self.rows), len(self.names)), dtype=float)
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                a[i, j] = v
        return a.tocsr(), Bounds(self.lo, self.hi), LinearConstraint(a.tocsr(), self.row_lo, self.row_hi)


def build(epsilon):
    p = DATA
    m = Model()
    wells = p["wells"]
    domains = p["decision_variables"]["domains"]
    fixed = p["decision_variables"]["fixed"]
    q = {}
    for well in wells:
        if well in fixed:
            q[well] = m.var("q." + well, fixed[well], fixed[well])
        else:
            q[well] = m.var("q." + well, *domains[well])
    m.row({i: 1 for i in q.values()}, hi=p["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    m.equal({Q: 20, **{i: -1 for i in q.values()}}, -600)
    own = {}
    for well in wells:
        own[well] = m.var("own." + well)
        m.equal({own[well]: 20, q[well]: -1}, -80)
    pwl = p["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", own["INJECT3"], **{k: pwl["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = m.pwl("Q2", Q, **{k: pwl["Q2"][k] for k in ("nodes", "values")})

    deficit, clip, r = {}, {}, {}
    for well in wells:
        coeff = p["layer1_deficit_models"][well]
        if coeff:
            deficit[well] = m.var("deficit." + well)
            eq = {deficit[well]: 1}
            for key, index in (("own", own[well]), ("Q", Q), ("own2", own2), ("Q2", Q2)):
                if key in coeff:
                    eq[index] = -coeff[key]
            m.equal(eq, coeff.get("intercept", 0))
            L, U = p["deficit_bounds"][well]
            assert L <= 0 <= U and U < (fixed.get(well) or domains[well][0])
            clip[well] = m.var("clip." + well, lo=0)
            active = m.var("positive." + well, binary=True)
            d, c = deficit[well], clip[well]
            m.row({c: 1, d: -1}, lo=0)
            m.row({c: 1, active: -U}, hi=0)
            m.row({c: 1, d: -1, active: -L}, hi=-L)
        else:
            deficit[well] = None
            clip[well] = None
        r[well] = m.var("r." + well)
        eq = {r[well]: 1, q[well]: -1}
        if clip[well] is not None:
            eq[clip[well]] = 1
        m.equal(eq, 0)

    extension = p["experimental_extension"]
    regimes = {}
    threshold = extension["regime_threshold"]
    for well in extension["wells"]:
        y = regimes[well] = m.var("regime." + well, binary=True)
        low, high = domains[well]
        # y=0 -> q<=T; y=1 -> q>=T; both permitted at equality.
        m.row({q[well]: 1, y: -(high - threshold)}, hi=threshold)
        m.row({q[well]: 1, y: -(threshold - low)}, lo=low)
    m.row({y: 1 for y in regimes.values()}, hi=extension["max_high_regimes"])
    m.row({q[w]: 1 for w in extension["wells"]}, hi=extension["group_capacity"])

    Z = m.var("Z")
    m.equal({Z: 20, **{i: -1 for i in r.values()}}, -600)
    Z2 = m.pwl("Z2", Z, **{k: pwl["Z2"][k] for k in ("nodes", "values")})
    F = m.var("FOPT")
    fc = p["layer2"]["FOPT"]["coefficients"]
    eq = {F: 1, Z2: -fc["Z2"]}
    for j, well in enumerate(wells, 1):
        eq[r[well]] = -fc[f"r{j}"] / 20
    m.equal(eq, fc["intercept"] - sum(fc[f"r{j}"] * 4 for j in range(1, 9)))
    W = m.var("FWIT")
    wc = p["layer2"]["FWIT"]["coefficients"]
    m.equal({W: 1, Z: -wc["Z"]}, wc["intercept"])
    m.row({W: 1}, hi=epsilon)
    return m, q, r, regimes, F, W


def interp(x, spec):
    nodes, values = spec["nodes"], spec["values"]
    for j in range(len(nodes) - 1):
        if nodes[j] - 1e-8 <= x <= nodes[j + 1] + 1e-8:
            t = (x - nodes[j]) / (nodes[j + 1] - nodes[j])
            return values[j] + t * (values[j + 1] - values[j])
    raise ValueError(f"PWL argument outside public nodes: {x}")


def direct(q):
    p = DATA
    Q = (sum(q.values()) - 600) / 20
    own2 = interp((q["INJECT3"] - 80) / 20, p["pwl_functions"]["own2_INJECT3"])
    Q2 = interp(Q, p["pwl_functions"]["Q2"])
    r = {}
    for w in p["wells"]:
        c = p["layer1_deficit_models"][w]
        own = (q[w] - 80) / 20
        d = c.get("intercept", 0) + c.get("own", 0) * own + c.get("Q", 0) * Q + c.get("own2", 0) * own2 + c.get("Q2", 0) * Q2
        r[w] = q[w] - min(max(d, 0), q[w])
    Z = (sum(r.values()) - 600) / 20
    fc = p["layer2"]["FOPT"]["coefficients"]
    F = fc["intercept"] + sum(fc[f"r{j}"] * (r[w] - 80) / 20 for j, w in enumerate(p["wells"], 1)) + fc["Z2"] * interp(Z, p["pwl_functions"]["Z2"])
    wc = p["layer2"]["FWIT"]["coefficients"]
    W = wc["intercept"] + wc["Z"] * Z
    return r, F, W


def solve(epsilon):
    m, q, r, regimes, F, W = build(epsilon)
    A, bounds, constraints = m.arrays()
    objective = np.zeros(len(m.names))
    objective[F] = -1
    result = milp(objective, integrality=m.integer, bounds=bounds, constraints=constraints,
                  options={"mip_rel_gap": 1e-9})
    labels = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}
    out = {"status": labels.get(result.status, "error"), "epsilon_FWIT": epsilon,
           "requested": None, "realized": None, "R": None, "FOPT": None,
           "FWIT": None, "solver_gap": None, "regimes": None}
    if result.x is not None:
        x = result.x
        out["requested"] = {w: float(x[i]) for w, i in q.items()}
        out["realized"] = {w: float(x[i]) for w, i in r.items()}
        out["R"] = float(sum(out["realized"].values()))
        out["FOPT"] = float(x[F])
        out["FWIT"] = float(x[W])
        out["solver_gap"] = float(result.mip_gap) if result.mip_gap is not None else None
        out["regimes"] = {w: int(round(x[i])) for w, i in regimes.items()}
        rd, fd, wd = direct(out["requested"])
        err = max([abs(out["realized"][w] - rd[w]) for w in r] + [abs(out["FOPT"] - fd), abs(out["FWIT"] - wd)])
        if err > 1e-4 or wd > epsilon + 1e-4:
            out["status"] = "validation_error"
            out["validation_error"] = err
    else:
        out["solver_message"] = str(result.message)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epsilon", required=True, type=float)
    ap.add_argument("--output", required=True, type=Path)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error("epsilon must be finite")
    result = solve(args.epsilon)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
