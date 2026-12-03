#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 model."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "shared" / "problema_p2_public.json"


class MILP:
    def __init__(self):
        self.names = []
        self.lower = []
        self.upper = []
        self.integrality = []
        self.rows = []
        self.row_lower = []
        self.row_upper = []

    def var(self, name, lower=-np.inf, upper=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lower)
        self.upper.append(1.0 if binary else upper)
        self.integrality.append(1 if binary else 0)
        return k

    def row(self, terms, lower=-np.inf, upper=np.inf):
        self.rows.append(terms)
        self.row_lower.append(lower)
        self.row_upper.append(upper)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, nodes, values):
        """Disaggregated adjacent-node convex combination, exact PWL graph."""
        n = len(nodes)
        assert n == len(values) and n >= 2
        assert all(nodes[j] < nodes[j + 1] for j in range(n - 1))
        y = self.var(name)
        lam = [self.var(f"{name}.lambda.{j}", lower=0) for j in range(n)]
        seg = [self.var(f"{name}.segment.{j}", binary=True) for j in range(n - 1)]
        self.eq({k: 1 for k in seg}, 1)
        self.eq({k: 1 for k in lam}, 1)
        self.eq({x: 1, **{k: -v for k, v in zip(lam, nodes)}}, 0)
        self.eq({y: 1, **{k: -v for k, v in zip(lam, values)}}, 0)
        for j, k in enumerate(lam):
            terms = {k: 1}
            if j > 0:
                terms[seg[j - 1]] = -1
            if j < n - 1:
                terms[seg[j]] = -1
            self.row(terms, upper=0)
        return y

    def solve(self, objective):
        ri, ci, values = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                if v:
                    ri.append(i)
                    ci.append(j)
                    values.append(v)
        matrix = coo_matrix((values, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for j, v in objective.items():
            c[j] = -v / 10000.0
        result = milp(c, integrality=np.array(self.integrality),
                      bounds=Bounds(self.lower, self.upper),
                      constraints=LinearConstraint(matrix, self.row_lower, self.row_upper),
                      options={"mip_rel_gap": 1e-9})
        if result.status != 0 or result.x is None:
            raise RuntimeError(f"MILP solver status {result.status}: {result.message}")
        return result


def build_and_solve(p, epsilon):
    m = MILP()
    wells = p["wells"]
    dv = p["decision_variables"]
    q = {}
    r = {}
    q_bounds = {}
    for w in wells:
        if w in dv["fixed"]:
            lo = hi = dv["fixed"][w]
        else:
            lo, hi = dv["domains"][w]
        q_bounds[w] = (lo, hi)
        q[w] = m.var(f"q.{w}", lo, hi)
        r[w] = m.var(f"r.{w}")
    m.row({q[w]: 1 for w in wells}, upper=dv["capacity_requested"])
    regime = {}
    if "experimental_extension" in p:
        ext = p["experimental_extension"]
        for w in ext["wells"]:
            lo, hi = q_bounds[w]
            y = m.var(f"regime.{w}", binary=True)
            regime[w] = y
            threshold = ext["regime_threshold"]
            m.row({q[w]: 1, y: -(hi - threshold)}, upper=threshold)
            m.row({q[w]: 1, y: -(threshold - lo)}, lower=lo)
        m.row({y: 1 for y in regime.values()}, upper=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, upper=ext["group_capacity"])
    Q = m.var("Q")
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    pwl = p["pwl_functions"]
    own2 = m.pwl("PWL.own2_INJECT3", own3, **{k: pwl["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = m.pwl("PWL.Q2", Q, **{k: pwl["Q2"][k] for k in ("nodes", "values")})

    for w in wells:
        mod = p["layer1_deficit_models"][w]
        if not mod:
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d = m.var(f"deficit.{w}")
        terms = {d: 1}
        intercept = mod.get("intercept", 0)
        if "own" in mod:
            terms[q[w]] = -mod["own"] / 20
            intercept -= 4 * mod["own"]
        if "Q" in mod:
            terms[Q] = -mod["Q"]
        if w == "INJECT3":
            terms[own2] = -mod["own2"]
            terms[Q2] = -mod["Q2"]
        m.eq(terms, intercept)
        L, U = p["deficit_bounds"][w]
        assert L < 0 < U
        # The supplied valid upper deficit bound is below the well's lower
        # requested rate, so clip(d, 0, q) equals max(d, 0) everywhere feasible.
        qmin = dv["fixed"].get(w, dv["domains"].get(w, [np.inf])[0])
        assert U < qmin
        t = m.var(f"positive_deficit.{w}", lower=0)
        b = m.var(f"positive_branch.{w}", binary=True)
        m.row({t: 1, d: -1}, lower=0)
        m.row({t: 1, d: -1, b: -L}, upper=-L)
        m.row({t: 1, b: -U}, upper=0)
        m.eq({r[w]: 1, q[w]: -1, t: 1}, 0)

    R = m.var("R")
    m.eq({R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl("PWL.Z2", Z, **{k: pwl["Z2"][k] for k in ("nodes", "values")})
    fw = p["layer2"]["FWIT"]["coefficients"]
    m.row({Z: fw["Z"]}, upper=epsilon - fw["intercept"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    objective = {r[w]: fc[f"r{i}"] / 20 for i, w in enumerate(wells, 1)}
    objective[Z2] = fc["Z2"]
    result = m.solve(objective)
    x = result.x
    requested = {w: float(x[q[w]]) for w in wells}
    realized = {w: float(x[r[w]]) for w in wells}
    fopt = fc["intercept"] + sum(fc[f"r{i}"] * (realized[w] - 80) / 20
                                   for i, w in enumerate(wells, 1)) + fc["Z2"] * x[Z2]
    fwit = fw["intercept"] + fw["Z"] * x[Z]
    solution = {
        "status": "optimal", "epsilon_FWIT": epsilon,
        "requested": requested, "realized": realized,
        "R": float(x[R]), "FOPT": float(fopt), "FWIT": float(fwit),
        "solver_gap": float(result.mip_gap),
    }
    if "experimental_extension" in p:
        solution["regimes"] = {w: int(round(x[y])) for w, y in regime.items()}
    return solution


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("--epsilon must be finite")
    p = json.loads(DATA.read_text())
    solution = build_and_solve(p, args.epsilon)
    args.output.write_text(json.dumps(solution, indent=2) + "\n")


if __name__ == "__main__":
    main()
