#!/usr/bin/env python3
"""Exact MILP for the public P2 instance; requires SciPy with HiGHS."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "shared/problema_p2_public.json").read_text())


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer, self.cost = [], [], [], [], []
        self.rows, self.lo, self.hi = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, integer=False, cost=0.0):
        j = len(self.names)
        self.names.append(name)
        self.lb.append(lo)
        self.ub.append(hi)
        self.integer.append(int(integer))
        self.cost.append(cost)
        return j

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append(dict(terms))
        self.lo.append(lo)
        self.hi.append(hi)

    def pwl(self, name, x, nodes, values):
        """Multiple-choice segment graph; adjacent segments share their endpoint."""
        if len(nodes) != len(values) or len(nodes) < 2 or any(a >= b for a, b in zip(nodes, nodes[1:])):
            raise ValueError(f"Invalid PWL table: {name}")
        y = self.var(name)
        segments, left, right = [], [], []
        for k in range(len(nodes) - 1):
            segments.append(self.var(f"{name}_segment_{k}", 0, 1, True))
            left.append(self.var(f"{name}_left_{k}", 0, 1))
            right.append(self.var(f"{name}_right_{k}", 0, 1))
            self.row({left[-1]: 1, right[-1]: 1, segments[-1]: -1}, 0, 0)
        self.row({j: 1 for j in segments}, 1, 1)
        xt = {x: 1}
        yt = {y: 1}
        for k in range(len(segments)):
            xt[left[k]] = -nodes[k]
            xt[right[k]] = -nodes[k + 1]
            yt[left[k]] = -values[k]
            yt[right[k]] = -values[k + 1]
        self.row(xt, 0, 0)
        self.row(yt, 0, 0)
        return y

    def solve(self):
        ii, jj, vv = [], [], []
        for k, row in enumerate(self.rows):
            for j, value in row.items():
                if value:
                    ii.append(k)
                    jj.append(j)
                    vv.append(value)
        matrix = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.array(self.cost), integrality=np.array(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(matrix, self.lo, self.hi),
                    options={"mip_rel_gap": 1e-9})


def build(epsilon):
    p = DATA
    m = Model()
    wells = p["wells"]
    domains = p["decision_variables"]["domains"]
    q = {}
    for name in wells:
        lo, hi = ([p["decision_variables"]["fixed"][name]] * 2
                  if name in p["decision_variables"]["fixed"] else domains[name])
        q[name] = m.var("q_" + name, lo, hi)
    m.row({j: 1 for j in q.values()}, hi=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.row({Q: 20, **{j: -1 for j in q.values()}}, -600, -600)
    own3 = m.var("own_INJECT3")
    m.row({own3: 20, q["INJECT3"]: -1}, -80, -80)
    own2 = m.pwl("own2_INJECT3", own3, p["pwl_functions"]["own2_INJECT3"]["nodes"], p["pwl_functions"]["own2_INJECT3"]["values"])
    Q2 = m.pwl("Q2", Q, p["pwl_functions"]["Q2"]["nodes"], p["pwl_functions"]["Q2"]["values"])
    r, d, c = {}, {}, {}
    for name in wells:
        r[name] = m.var("r_" + name, 0)
        if not p["layer1_deficit_models"][name]:
            m.row({r[name]: 1, q[name]: -1}, 0, 0)
            continue
        d[name] = m.var("deficit_" + name)
        c[name] = m.var("clipped_" + name, 0)
        model = p["layer1_deficit_models"][name]
        eq = {d[name]: 1, Q: -model.get("Q", 0), Q2: -model.get("Q2", 0)}
        if name == "INJECT3":
            eq[own3] = -model.get("own", 0)
            eq[own2] = -model.get("own2", 0)
        else:
            # own_i=(q_i-80)/20; move constant to the RHS.
            eq[q[name]] = -model.get("own", 0) / 20
        rhs = model.get("intercept", 0) - (4 * model.get("own", 0) if name != "INJECT3" else 0)
        m.row(eq, rhs, rhs)
        L, U = p["deficit_bounds"][name]
        if U >= (p["decision_variables"]["fixed"].get(name) or domains[name][0]):
            raise ValueError("Clipping at q cannot be ruled out")
        # Rounded public interval bounds are expanded slightly for numerical safety.
        L -= 1e-7
        U += 1e-7
        b = m.var("positive_" + name, 0, 1, True)
        m.row({c[name]: 1, d[name]: -1}, lo=0)
        m.row({c[name]: 1, b: -U}, hi=0)
        m.row({c[name]: 1, d[name]: -1, b: -L}, hi=-L)
        m.row({r[name]: 1, q[name]: -1, c[name]: 1}, 0, 0)
    Z = m.var("Z")
    m.row({Z: 20, **{j: -1 for j in r.values()}}, -600, -600)
    Z2 = m.pwl("Z2", Z, p["pwl_functions"]["Z2"]["nodes"], p["pwl_functions"]["Z2"]["values"])
    fcoef = p["layer2"]["FOPT"]["coefficients"]
    # Minimizing -FOPT is equivalent to maximizing FOPT.
    m.cost[Z2] = -fcoef["Z2"]
    for i, name in enumerate(wells, 1):
        m.cost[r[name]] = -fcoef[f"r{i}"] / 20
    wcoef = p["layer2"]["FWIT"]["coefficients"]
    m.row({Z: 1}, hi=(epsilon - wcoef["intercept"]) / wcoef["Z"])
    ext = p.get("experimental_extension")
    regimes = {}
    if ext:
        threshold = ext["regime_threshold"]
        for name in ext["wells"]:
            lo, hi = domains[name]
            y = m.var("regime_" + name, 0, 1, True)
            regimes[name] = y
            m.row({q[name]: 1, y: -(hi - threshold)}, hi=threshold)
            m.row({q[name]: 1, y: -(threshold - lo)}, lo=lo)
        m.row({j: 1 for j in regimes.values()}, hi=ext["max_high_regimes"])
        m.row({q[name]: 1 for name in ext["wells"]}, hi=ext["group_capacity"])
    return m, q, r, Z, Z2, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    result = {"status": "error", "epsilon_FWIT": args.epsilon, "requested": None,
              "realized": None, "R": None, "FOPT": None, "FWIT": None,
              "solver_gap": None}
    try:
        m, q, r, Z, Z2, regimes = build(args.epsilon)
        opt = m.solve()
        result["status"] = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded"}.get(opt.status, "error")
        result["solver_gap"] = float(opt.mip_gap) if getattr(opt, "mip_gap", None) is not None else None
        if opt.x is not None:
            x = opt.x
            result["requested"] = {name: float(x[j]) for name, j in q.items()}
            result["realized"] = {name: float(x[j]) for name, j in r.items()}
            result["R"] = sum(result["realized"].values())
            fcoef = DATA["layer2"]["FOPT"]["coefficients"]
            result["FOPT"] = fcoef["intercept"] + sum(
                fcoef[f"r{i}"] * (result["realized"][name] - 80) / 20
                for i, name in enumerate(DATA["wells"], 1)) + fcoef["Z2"] * x[Z2]
            wcoef = DATA["layer2"]["FWIT"]["coefficients"]
            result["FWIT"] = wcoef["intercept"] + wcoef["Z"] * x[Z]
            if regimes:
                result["regimes"] = {name: int(round(x[j])) for name, j in regimes.items()}
        if result["status"] == "error":
            result["message"] = str(opt.message)
    except Exception as exc:
        result["message"] = f"{type(exc).__name__}: {exc}"
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
