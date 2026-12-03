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
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names = []
        self.lb = []
        self.ub = []
        self.integer = []
        self.rows = []
        self.objective = {}

    def var(self, name, lb=-math.inf, ub=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lb)
        self.ub.append(1.0 if binary else ub)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, name, terms, lb=-math.inf, ub=math.inf):
        combined = {}
        for k, v in terms.items():
            combined[k] = combined.get(k, 0.0) + float(v)
        self.rows.append((name, combined, float(lb), float(ub)))

    def eq(self, name, terms, rhs):
        self.row(name, terms, rhs, rhs)

    def pwl(self, key, argument, data):
        nodes, values = data["nodes"], data["values"]
        n = len(nodes)
        lam = [self.var(f"{key}.lambda[{j}]", 0, 1) for j in range(n)]
        seg = [self.var(f"{key}.segment[{j}]", binary=True) for j in range(n - 1)]
        value = self.var(f"{key}.value")
        self.eq(f"{key}.lambda_sum", {j: 1 for j in lam}, 1)
        self.eq(f"{key}.segment_sum", {j: 1 for j in seg}, 1)
        self.eq(f"{key}.argument", {argument: 1, **{lam[j]: -nodes[j] for j in range(n)}}, 0)
        self.eq(f"{key}.value_definition", {value: 1, **{lam[j]: -values[j] for j in range(n)}}, 0)
        for j in range(n):
            terms = {lam[j]: 1}
            if j > 0:
                terms[seg[j - 1]] = -1
            if j < n - 1:
                terms[seg[j]] = -1
            self.row(f"{key}.adjacency[{j}]", terms, ub=0)
        return value

    def arrays(self):
        rr, cc, vv = [], [], []
        for i, (_, terms, _, _) in enumerate(self.rows):
            for j, v in terms.items():
                if v:
                    rr.append(i)
                    cc.append(j)
                    vv.append(v)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return a, np.array([r[2] for r in self.rows]), np.array([r[3] for r in self.rows])

    def export(self, path, data):
        document = {
            "schema": "p2-exact-milp-v1",
            "source": "shared/problema_p2_public.json",
            "epsilon_parameter": {"row": "epsilon_FWIT", "upper_bound": "(epsilon_FWIT - FWIT.intercept)/FWIT.Z"},
            "objective": {"sense": "maximize", "constant": data["layer2"]["FOPT"]["coefficients"]["intercept"]
                          - 4 * sum(data["layer2"]["FOPT"]["coefficients"][f"r{i}"] for i in range(1, 9)),
                          "coefficients": {self.names[k]: v for k, v in self.objective.items()}},
            "variables": [{"name": name, "lower": None if not math.isfinite(self.lb[i]) else self.lb[i],
                           "upper": None if not math.isfinite(self.ub[i]) else self.ub[i],
                           "binary": bool(self.integer[i])} for i, name in enumerate(self.names)],
            "rows": [{"name": name, "lower": None if not math.isfinite(lo) else lo,
                      "upper": "(epsilon_FWIT - FWIT.intercept)/FWIT.Z" if name == "epsilon_FWIT"
                               else (None if not math.isfinite(hi) else hi),
                      "coefficients": {self.names[k]: v for k, v in terms.items() if v}}
                     for name, terms, lo, hi in self.rows],
        }
        Path(path).write_text(json.dumps(document, indent=2) + "\n")


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    domains = data["decision_variables"]["domains"]
    q = {}
    for well in wells:
        if well in data["decision_variables"]["fixed"]:
            fixed = data["decision_variables"]["fixed"][well]
            q[well] = m.var(f"q.{well}", fixed, fixed)
        else:
            q[well] = m.var(f"q.{well}", *domains[well])
    m.row("requested_capacity", {v: 1 for v in q.values()}, ub=data["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq("Q_definition", {Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq("own3_definition", {own3: 20, q["INJECT3"]: -1}, -80)
    own3_sq = m.pwl("own2_INJECT3", own3, data["pwl_functions"]["own2_INJECT3"])
    Q_sq = m.pwl("Q2", Q, data["pwl_functions"]["Q2"])
    r, regimes = {}, {}
    for well in wells:
        coeff = data["layer1_deficit_models"][well]
        if not coeff:
            r[well] = m.var(f"r.{well}")
            m.eq(f"realized.{well}", {r[well]: 1, q[well]: -1}, 0)
            continue
        d = m.var(f"deficit.{well}")
        terms = {d: 1, Q: -coeff.get("Q", 0), own3_sq: -coeff.get("own2", 0), Q_sq: -coeff.get("Q2", 0)}
        if "own" in coeff:
            if well == "INJECT3":
                terms[own3] = -coeff["own"]
            else:
                terms[q[well]] = -coeff["own"] / 20
        rhs = coeff.get("intercept", 0) - (coeff.get("own", 0) * 4 if well != "INJECT3" else 0)
        m.eq(f"deficit_definition.{well}", terms, rhs)
        c = m.var(f"clip.{well}")
        y = m.var(f"regime.{well}", binary=True)
        regimes[well] = y
        L, U = data["deficit_bounds"][well]
        m.row(f"clip_lower_deficit.{well}", {c: 1, d: -1}, lb=0)
        m.row(f"clip_lower_zero.{well}", {c: 1}, lb=0)
        m.row(f"clip_upper_deficit.{well}", {c: 1, d: -1, y: -L}, ub=-L)
        m.row(f"clip_upper_zero.{well}", {c: 1, y: -U}, ub=0)
        r[well] = m.var(f"r.{well}")
        m.eq(f"realized.{well}", {r[well]: 1, q[well]: -1, c: 1}, 0)
    Z = m.var("Z")
    m.eq("Z_definition", {Z: 20, **{v: -1 for v in r.values()}}, -600)
    Z_sq = m.pwl("Z2", Z, data["pwl_functions"]["Z2"])
    fcoeff = data["layer2"]["FOPT"]["coefficients"]
    m.objective = {r[well]: fcoeff[f"r{i}"] / 20 for i, well in enumerate(wells, 1)}
    m.objective[Z_sq] = fcoeff["Z2"]
    fw = data["layer2"]["FWIT"]["coefficients"]
    m.row("epsilon_FWIT", {Z: 1}, ub=(epsilon - fw["intercept"]) / fw["Z"])
    return m, q, r, regimes, Z, Z_sq


def solve(data, epsilon):
    m, q, r, regimes, Z, Z_sq = build(data, epsilon)
    a, lb, ub = m.arrays()
    c = np.zeros(len(m.names))
    for k, v in m.objective.items():
        c[k] = -v / 1000
    result = milp(c, integrality=np.array(m.integer), bounds=Bounds(m.lb, m.ub),
                  constraints=LinearConstraint(a, lb, ub),
                  options={"mip_rel_gap": 1e-9, "time_limit": 300})
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(result.status, "error")
    output = {"status": status, "epsilon_FWIT": epsilon, "requested": None, "realized": None,
              "R": None, "FOPT": None, "FWIT": None,
              "solver_gap": float(result.mip_gap) if getattr(result, "mip_gap", None) is not None else None}
    if result.x is not None:
        x = result.x
        requested = {well: float(x[q[well]]) for well in data["wells"]}
        realized = {well: float(x[r[well]]) for well in data["wells"]}
        R = sum(realized.values())
        f = data["layer2"]["FOPT"]["coefficients"]
        FOPT = f["intercept"] + sum(f[f"r{i}"] * (realized[w] - 80) / 20
                                               for i, w in enumerate(data["wells"], 1)) + f["Z2"] * x[Z_sq]
        fw = data["layer2"]["FWIT"]["coefficients"]
        output.update(requested=requested, realized=realized, R=R, FOPT=float(FOPT),
                      FWIT=float(fw["intercept"] + fw["Z"] * x[Z]),
                      regimes={well: int(round(x[regimes[well]])) if well in regimes else 0 for well in data["wells"]})
    return output, m


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    data = json.loads(PUBLIC.read_text())
    try:
        result, _ = solve(data, args.epsilon)
    except Exception as exc:
        result = {"status": "error", "epsilon_FWIT": args.epsilon, "requested": None,
                  "realized": None, "R": None, "FOPT": None, "FWIT": None,
                  "solver_gap": None, "error": f"{type(exc).__name__}: {exc}"}
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
