#!/usr/bin/env python3
"""Exact MILP for the public P2 problem (continuous PWL graphs, no extrapolation)."""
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
        self.lower = []
        self.upper = []
        self.integer = []
        self.rows = []
        self.objective = {}

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, name, terms, lo=-math.inf, hi=math.inf):
        coeffs = {int(k): float(v) for k, v in terms.items() if v != 0}
        self.rows.append((name, coeffs, float(lo), float(hi)))

    def eq(self, name, terms, rhs):
        self.row(name, terms, rhs, rhs)

    def pwl(self, key, x, nodes, values):
        """Convex combination restricted to one consecutive node pair."""
        n = len(nodes)
        assert n == len(values) and n >= 2
        lam = [self.var(f"lambda_{key}_{j}", 0, 1) for j in range(n)]
        seg = [self.var(f"segment_{key}_{j}", binary=True) for j in range(n - 1)]
        y = self.var(f"pwl_{key}", min(values), max(values))
        self.eq(f"{key}_lambda_sum", {j: 1 for j in lam}, 1)
        self.eq(f"{key}_segment_sum", {j: 1 for j in seg}, 1)
        self.eq(f"{key}_argument", {x: 1, **{j: -v for j, v in zip(lam, nodes)}}, 0)
        self.eq(f"{key}_value", {y: 1, **{j: -v for j, v in zip(lam, values)}}, 0)
        for j, l in enumerate(lam):
            terms = {l: 1}
            if j > 0:
                terms[seg[j - 1]] = -1
            if j < n - 1:
                terms[seg[j]] = -1
            self.row(f"{key}_adjacency_{j}", terms, hi=0)
        return y

    def solve(self, epsilon):
        rr, cc, vv = [], [], []
        for k, (_, terms, _, _) in enumerate(self.rows):
            for j, v in terms.items():
                rr.append(k)
                cc.append(j)
                vv.append(v)
        a = coo_matrix((np.array(vv), (np.array(rr), np.array(cc))),
                       shape=(len(self.rows), len(self.names))).tocsr()
        lower = np.array([r[2] for r in self.rows])
        upper = np.array([epsilon if r[0] == "epsilon_FWIT" else r[3] for r in self.rows])
        c = np.zeros(len(self.names))
        for j, v in self.objective.items():
            c[j] = v
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(a, lower, upper),
                    options={"mip_rel_gap": 1e-9})

    def export(self):
        return {
            "kind": "parameterized_exact_MILP",
            "objective_sense": "minimize negative FOPT, omitting its constant",
            "epsilon_parameter": {"row": "epsilon_FWIT",
                                  "upper_rhs": "epsilon_FWIT - FWIT_intercept"},
            "variables": [{"name": n, "lower": lo if math.isfinite(lo) else None,
                           "upper": hi if math.isfinite(hi) else None,
                           "type": "binary" if it else "continuous"}
                          for n, lo, hi, it in zip(self.names, self.lower, self.upper, self.integer)],
            "objective": {self.names[j]: v for j, v in self.objective.items()},
            "constraints": [{"name": n, "coefficients": {self.names[j]: v for j, v in terms.items()},
                             "lower": lo if math.isfinite(lo) else None,
                             "upper": "epsilon_FWIT - FWIT_intercept" if n == "epsilon_FWIT" else
                                      (hi if math.isfinite(hi) else None)}
                            for n, terms, lo, hi in self.rows],
        }


def build(p):
    m = Model()
    wells = p["wells"]
    fixed = p["decision_variables"]["fixed"]
    domains = p["decision_variables"]["domains"]
    q = {}
    for w in wells:
        lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
        q[w] = m.var(f"q_{w}", lo, hi)
    m.row("requested_capacity", {j: 1 for j in q.values()},
          hi=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q", p["pwl_functions"]["Q2"]["nodes"][0],
              p["pwl_functions"]["Q2"]["nodes"][-1])
    m.eq("Q_definition", {Q: 20, **{j: -1 for j in q.values()}}, -600)
    own = {}
    for w in wells:
        own[w] = m.var(f"own_{w}")
        m.eq(f"own_definition_{w}", {own[w]: 20, q[w]: -1}, -80)
    pf = p["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", own["INJECT3"],
                 pf["own2_INJECT3"]["nodes"], pf["own2_INJECT3"]["values"])
    Q2 = m.pwl("Q2", Q, pf["Q2"]["nodes"], pf["Q2"]["values"])
    r = {}
    for w in wells:
        coeff = p["layer1_deficit_models"][w]
        d = m.var(f"deficit_{w}")
        terms = {d: 1}
        if "own" in coeff:
            terms[own[w]] = -coeff["own"]
        if "Q" in coeff:
            terms[Q] = -coeff["Q"]
        if "own2" in coeff:
            terms[own2] = -coeff["own2"]
        if "Q2" in coeff:
            terms[Q2] = -coeff["Q2"]
        m.eq(f"deficit_definition_{w}", terms, coeff.get("intercept", 0))
        lo, hi = p["deficit_bounds"][w]
        qlo = fixed[w] if w in fixed else domains[w][0]
        if hi >= qlo:
            raise ValueError(f"Cannot prove upper clip inactive for {w}")
        t = m.var(f"positive_deficit_{w}", 0, max(0, hi))
        if not (lo == hi == 0):
            b = m.var(f"clip_active_{w}", binary=True)
            m.row(f"clip_ge_deficit_{w}", {t: 1, d: -1}, lo=0)
            m.row(f"clip_le_active_{w}", {t: 1, b: -hi}, hi=0)
            m.row(f"clip_le_deficit_{w}", {t: 1, d: -1, b: -lo}, hi=-lo)
        r[w] = m.var(f"r_{w}")
        m.eq(f"realized_definition_{w}", {r[w]: 1, q[w]: -1, t: 1}, 0)
    R = m.var("R")
    m.eq("R_definition", {R: 1, **{j: -1 for j in r.values()}}, 0)
    Z = m.var("Z", pf["Z2"]["nodes"][0], pf["Z2"]["nodes"][-1])
    m.eq("Z_definition", {Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, pf["Z2"]["nodes"], pf["Z2"]["values"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    for i, w in enumerate(wells, 1):
        m.objective[r[w]] = -fc[f"r{i}"] / 20
    m.objective[Z2] = -fc["Z2"]
    fw = p["layer2"]["FWIT"]["coefficients"]
    m.row("epsilon_FWIT", {Z: fw["Z"]}, hi=math.inf)
    regimes = {}
    if "experimental_extension" in p:
        e = p["experimental_extension"]
        for w in e["wells"]:
            if w in fixed:
                lo = hi = fixed[w]
            else:
                lo, hi = domains[w]
            threshold = e["regime_threshold"]
            regimes[w] = m.var(f"regime_{w}", binary=True)
            y = regimes[w]
            m.row(f"regime_lower_{w}", {q[w]: 1, y: -(threshold-lo)}, lo=lo)
            m.row(f"regime_upper_{w}", {q[w]: 1, y: -(hi-threshold)}, hi=threshold)
        m.row("regime_cardinality", {y: 1 for y in regimes.values()},
              hi=e["max_high_regimes"])
        m.row("regime_group_capacity", {q[w]: 1 for w in e["wells"]},
              hi=e["group_capacity"])
    return m, q, r, R, Z, Z2, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    m, q, r, R, Z, Z2, regimes = build(p)
    # The row is written in the normalized form beta_Z*Z <= epsilon-intercept.
    fw = p["layer2"]["FWIT"]["coefficients"]
    result = m.solve(args.epsilon - fw["intercept"])
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded"}.get(result.status, "error")
    out = {"status": status, "epsilon_FWIT": args.epsilon, "requested": None,
           "realized": None, "R": None, "FOPT": None, "FWIT": None,
           "solver_gap": None}
    if "experimental_extension" in p:
        out["regimes"] = None
    if result.x is not None:
        x = result.x
        out["requested"] = {w: float(x[j]) for w, j in q.items()}
        out["realized"] = {w: float(x[j]) for w, j in r.items()}
        out["R"] = float(sum(out["realized"].values()))
        out["FWIT"] = float(fw["intercept"] + fw["Z"] * x[Z])
        fc = p["layer2"]["FOPT"]["coefficients"]
        out["FOPT"] = float(fc["intercept"] + sum(fc[f"r{i}"] *
                            (out["realized"][w] - 80) / 20
                            for i, w in enumerate(p["wells"], 1)) + fc["Z2"] * x[Z2])
        gap = getattr(result, "mip_gap", None)
        out["solver_gap"] = float(gap) if gap is not None and math.isfinite(gap) else None
        if regimes:
            out["regimes"] = {w: int(round(x[j])) for w, j in regimes.items()}
    args.output.write_text(json.dumps(out, indent=2) + "\n")
    if status not in ("optimal", "infeasible"):
        raise SystemExit(f"MILP solver status: {status}: {result.message}")


if __name__ == "__main__":
    main()
