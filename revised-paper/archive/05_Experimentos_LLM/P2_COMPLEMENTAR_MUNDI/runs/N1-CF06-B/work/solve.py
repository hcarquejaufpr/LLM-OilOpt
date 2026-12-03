#!/usr/bin/env python3
"""Exact disjunctive MILP for the public P2 specification."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix


ROOT = Path(__file__).resolve().parent
SPEC = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.variables = {}
        self.rows = []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        if name in self.variables:
            raise ValueError(name)
        self.variables[name] = {"lb": float(lo), "ub": float(hi), "binary": binary}
        return name

    def row(self, name, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({"name": name, "terms": {k: float(v) for k, v in terms.items() if v},
                          "lb": float(lo), "ub": float(hi)})

    def eq(self, name, terms, rhs):
        self.row(name, terms, rhs, rhs)

    def pwl(self, name, argument, values):
        nodes, ordinates = values["nodes"], values["values"]
        if len(nodes) != len(ordinates) or len(nodes) < 2 or any(b <= a for a, b in zip(nodes, nodes[1:])):
            raise ValueError("invalid PWL nodes")
        y = self.var("pwl_" + name)
        lam = [self.var(f"lambda_{name}_{j}", 0, 1) for j in range(len(nodes))]
        seg = [self.var(f"segment_{name}_{j}", 0, 1, True) for j in range(len(nodes)-1)]
        self.eq(f"pwl_{name}_weight", {v: 1 for v in lam}, 1)
        self.eq(f"pwl_{name}_segment", {v: 1 for v in seg}, 1)
        for j, v in enumerate(lam):
            terms = {v: 1}
            if j > 0:
                terms[seg[j-1]] = -1
            if j < len(seg):
                terms[seg[j]] = -1
            self.row(f"pwl_{name}_adjacency_{j}", terms, hi=0)
        self.eq(f"pwl_{name}_argument", {argument: 1, **{v: -x for v, x in zip(lam, nodes)}}, 0)
        self.eq(f"pwl_{name}_value", {y: 1, **{v: -x for v, x in zip(lam, ordinates)}}, 0)
        return y

    def arrays(self, objective):
        names = list(self.variables)
        ix = {n: i for i, n in enumerate(names)}
        a = lil_matrix((len(self.rows), len(names)), dtype=float)
        for i, row in enumerate(self.rows):
            for n, v in row["terms"].items():
                a[i, ix[n]] = v
        c = np.array([-objective.get(n, 0) for n in names], dtype=float)
        bounds = Bounds([self.variables[n]["lb"] for n in names],
                        [self.variables[n]["ub"] for n in names])
        integrality = np.array([int(self.variables[n]["binary"]) for n in names])
        constraints = LinearConstraint(a.tocsr(), [r["lb"] for r in self.rows],
                                       [r["ub"] for r in self.rows])
        return names, c, integrality, bounds, constraints


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    fixed = p["decision_variables"]["fixed"]
    domains = p["decision_variables"]["domains"]
    q, r = {}, {}
    for w in wells:
        lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
        q[w] = m.var("q_" + w, lo, hi)
        r[w] = m.var("r_" + w)  # exact equation below defines r; no auxiliary r bounds
    m.row("capacity_requested", {q[w]: 1 for w in wells}, hi=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    Z = m.var("Z")
    R = m.var("R")
    FOPT = m.var("FOPT")
    FWIT = m.var("FWIT")
    m.eq("normalize_Q", {Q: 1, **{q[w]: -0.05 for w in wells}}, -30)
    m.eq("normalize_Z", {Z: 1, **{r[w]: -0.05 for w in wells}}, -30)
    m.eq("total_realized", {R: 1, **{r[w]: -1 for w in wells}}, 0)

    own3 = m.var("own_INJECT3")
    m.eq("normalize_own_INJECT3", {own3: 1, q["INJECT3"]: -0.05}, -4)
    own2 = m.pwl("own2_INJECT3", own3, p["pwl_functions"]["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, p["pwl_functions"]["Q2"])

    for w in wells:
        model = p["layer1_deficit_models"][w]
        if not model:
            m.eq("realized_" + w, {r[w]: 1, q[w]: -1}, 0)
            continue
        d = m.var("deficit_" + w)
        owncoef = model.get("own", 0)
        terms = {d: 1, q[w]: -0.05*owncoef, Q: -model.get("Q", 0)}
        if w == "INJECT3":
            terms[own2] = -model["own2"]
            terms[Q2] = -model["Q2"]
        m.eq("deficit_formula_" + w, terms, model.get("intercept", 0)-4*owncoef)
        lower, upper = p["deficit_bounds"][w]
        # The public bounds certify d < min(q) globally; the upper clip is inactive.
        qmin = fixed[w] if w in fixed else domains[w][0]
        if upper >= qmin:
            raise ValueError("public deficit bound cannot certify upper clip")
        clip = m.var("clip_" + w)
        active = m.var("clip_active_" + w, 0, 1, True)
        m.row("clip_ge_deficit_" + w, {clip: 1, d: -1}, lo=0)
        m.row("clip_ge_zero_" + w, {clip: 1}, lo=0)
        # A tiny outward allowance accommodates decimal rounding of certified bounds.
        m.row("clip_le_active_" + w, {clip: 1, active: -(upper+1e-8)}, hi=0)
        m.row("clip_le_deficit_" + w,
              {clip: 1, d: -1, active: -(lower-1e-8)}, hi=-(lower-1e-8))
        m.eq("realized_" + w, {r[w]: 1, q[w]: -1, clip: 1}, 0)

    Z2 = m.pwl("Z2", Z, p["pwl_functions"]["Z2"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    fterms = {FOPT: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        fterms[r[w]] = -fc[f"r{i}"]/20
    m.eq("FOPT_definition", fterms,
         fc["intercept"]-4*sum(fc[f"r{i}"] for i in range(1, len(wells)+1)))
    wc = p["layer2"]["FWIT"]["coefficients"]
    m.eq("FWIT_definition", {FWIT: 1, Z: -wc["Z"]}, wc["intercept"])
    m.row("epsilon_FWIT", {FWIT: 1}, hi=epsilon)

    regimes = {}
    if "experimental_extension" in p:
        ext = p["experimental_extension"]
        for w in ext["wells"]:
            y = regimes[w] = m.var("regime_" + w, 0, 1, True)
            lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
            t = ext["regime_threshold"]
            m.row("regime_upper_" + w, {q[w]: 1, y: -(hi-t)}, hi=t)
            m.row("regime_lower_" + w, {q[w]: 1, y: -(t-lo)}, lo=lo)
        m.row("regime_cardinality", {v: 1 for v in regimes.values()}, hi=ext["max_high_regimes"])
        m.row("regime_group_capacity", {q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    return m, {"q": q, "r": r, "R": R, "FOPT": FOPT, "FWIT": FWIT, "regimes": regimes}


def solve(epsilon):
    p = json.loads(SPEC.read_text())
    m, refs = build(p, epsilon)
    names, c, integrality, bounds, constraints = m.arrays({refs["FOPT"]: 1})
    result = milp(c, integrality=integrality, bounds=bounds, constraints=constraints,
                  options={"mip_rel_gap": 1e-9, "time_limit": 110})
    if result.x is None:
        return {"status": "infeasible" if result.status == 2 else "error",
                "epsilon_FWIT": epsilon, "requested": None, "realized": None,
                "R": None, "FOPT": None, "FWIT": None,
                "message": result.message, "solver_gap": None}
    x = dict(zip(names, result.x))
    out = {"status": "optimal" if result.status == 0 else "feasible",
           "epsilon_FWIT": epsilon,
           "requested": {w: float(x[v]) for w, v in refs["q"].items()},
           "realized": {w: float(x[v]) for w, v in refs["r"].items()},
           "R": float(x[refs["R"]]), "FOPT": float(x[refs["FOPT"]]),
           "FWIT": float(x[refs["FWIT"]]),
           "solver_gap": float(result.mip_gap) if result.mip_gap is not None else None}
    if refs["regimes"]:
        out["regimes"] = {w: int(round(x[v])) for w, v in refs["regimes"].items()}
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    result = solve(args.epsilon)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
