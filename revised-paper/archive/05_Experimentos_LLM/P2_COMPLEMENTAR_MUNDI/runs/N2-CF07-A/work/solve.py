#!/usr/bin/env python3
"""Exact MILP for the public P2 instance, including its experimental extension."""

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
        self.names, self.lower, self.upper, self.integer, self.cost = [], [], [], [], []
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lb=-np.inf, ub=np.inf, binary=False, cost=0.0):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(float(lb))
        self.upper.append(float(ub))
        self.integer.append(1 if binary else 0)
        self.cost.append(float(cost))
        return i

    def row(self, terms, lb=-np.inf, ub=np.inf):
        self.rows.append({i: v for i, v in terms.items() if v != 0})
        self.row_lower.append(float(lb))
        self.row_upper.append(float(ub))

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def solve(self):
        rr, cc, vv = [], [], []
        for j, row in enumerate(self.rows):
            for i, value in row.items():
                rr.append(j)
                cc.append(i)
                vv.append(value)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsc()
        return milp(np.array(self.cost), integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(a, self.row_lower, self.row_upper),
                    options={"mip_rel_gap": 1e-9})


def add_pwl(m, label, x_terms, x_constant, table):
    """Convex-combination graph with one active adjacent node pair."""
    nodes, values = table["nodes"], table["values"]
    lam = [m.var(f"{label}.lambda.{j}", lb=0, ub=1) for j in range(len(nodes))]
    seg = [m.var(f"{label}.segment.{j}", lb=0, ub=1, binary=True)
           for j in range(len(nodes)-1)]
    out = m.var(f"{label}.value")
    m.eq({i: 1 for i in lam}, 1)
    m.eq({i: 1 for i in seg}, 1)
    for j, i in enumerate(lam):
        row = {i: 1}
        if j > 0:
            row[seg[j-1]] = -1
        if j < len(seg):
            row[seg[j]] = -1
        m.row(row, ub=0)
    row = dict(x_terms)
    for i, node in zip(lam, nodes):
        row[i] = row.get(i, 0) - node
    m.eq(row, -x_constant)
    m.eq({out: 1, **{i: -v for i, v in zip(lam, values)}}, 0)
    return out


def build(epsilon):
    m = Model()
    domains = DATA["decision_variables"]["domains"]
    q = {}
    for well in WELLS:
        lo, hi = (79.5, 79.5) if well == "INJECT1" else domains[well]
        q[well] = m.var(f"q.{well}", lo, hi)
    m.row({i: 1 for i in q.values()}, ub=DATA["decision_variables"]["capacity_requested"])
    q_terms = {i: 1/20 for i in q.values()}
    q2 = add_pwl(m, "Q2", q_terms, -30, DATA["pwl_functions"]["Q2"])
    own3 = add_pwl(m, "own2_INJECT3", {q["INJECT3"]: 1/20}, -4,
                   DATA["pwl_functions"]["own2_INJECT3"])

    r = {}
    for well in WELLS:
        coeff = DATA["layer1_deficit_models"][well]
        if not coeff:
            r[well] = q[well]
            continue
        d = m.var(f"deficit.{well}")
        row = {d: 1}
        constant = coeff.get("intercept", 0) - 4*coeff.get("own", 0) - 30*coeff.get("Q", 0)
        if "own" in coeff:
            row[q[well]] = row.get(q[well], 0) - coeff["own"]/20
        if "Q" in coeff:
            for i in q.values():
                row[i] = row.get(i, 0) - coeff["Q"]/20
        if "own2" in coeff:
            row[own3] = -coeff["own2"]
        if "Q2" in coeff:
            row[q2] = -coeff["Q2"]
        m.eq(row, constant)

        # Valid public bounds supply M values only. Since U < min(q),
        # clip(d,0,q) = max(d,0) throughout the original domains.
        lo, hi = DATA["deficit_bounds"][well]
        q_min = 79.5 if well == "INJECT1" else domains[well][0]
        if not hi < q_min:
            raise ValueError(f"Upper clip may be active for {well}")
        c = m.var(f"clipped_deficit.{well}", lb=0)
        b = m.var(f"positive_deficit.{well}", 0, 1, binary=True)
        m.row({c: 1, d: -1}, lb=0)
        m.row({c: 1, d: -1, b: -lo}, ub=-lo)
        m.row({c: 1, b: -hi}, ub=0)
        r[well] = m.var(f"r.{well}")
        m.eq({r[well]: 1, q[well]: -1, c: 1}, 0)

    z2 = add_pwl(m, "Z2", {i: 1/20 for i in r.values()}, -30,
                 DATA["pwl_functions"]["Z2"])
    # FWIT = intercept + beta_Z * (sum(r)-600)/20.
    wit = DATA["layer2"]["FWIT"]["coefficients"]
    m.row({i: wit["Z"]/20 for i in r.values()},
          ub=epsilon - wit["intercept"] + 30*wit["Z"])

    regimes = {}
    ext = DATA["experimental_extension"]
    threshold = ext["regime_threshold"]
    for well in ext["wells"]:
        y = m.var(f"regime.{well}", 0, 1, binary=True)
        regimes[well] = y
        lo, hi = domains[well]
        # y=0: q<=threshold; y=1: q>=threshold. Equality permits either.
        m.row({q[well]: 1, y: -(hi-threshold)}, ub=threshold)
        m.row({q[well]: 1, y: -(threshold-lo)}, lb=lo)
    m.row({i: 1 for i in regimes.values()}, ub=ext["max_high_regimes"])
    m.row({q[well]: 1 for well in ext["wells"]}, ub=ext["group_capacity"])

    opt = DATA["layer2"]["FOPT"]["coefficients"]
    for j, well in enumerate(WELLS, start=1):
        m.cost[r[well]] -= opt[f"r{j}"]/20
    m.cost[z2] -= opt["Z2"]
    return m, q, r, regimes


def interpolate(table, x):
    nodes, values = table["nodes"], table["values"]
    if x < nodes[0]-1e-6 or x > nodes[-1]+1e-6:
        raise ValueError("Solution lies outside the public interpolation range")
    for j in range(len(nodes)-1):
        if x <= nodes[j+1]+1e-10:
            t = (x-nodes[j])/(nodes[j+1]-nodes[j])
            return values[j] + t*(values[j+1]-values[j])
    return values[-1]


def evaluate(requested):
    total = sum(requested.values())
    Q = (total-600)/20
    p = DATA["pwl_functions"]
    realized = {}
    for well in WELLS:
        c = DATA["layer1_deficit_models"][well]
        own = (requested[well]-80)/20
        d = c.get("intercept", 0) + c.get("own", 0)*own + c.get("Q", 0)*Q
        if "own2" in c:
            d += c["own2"]*interpolate(p["own2_INJECT3"], own)
        if "Q2" in c:
            d += c["Q2"]*interpolate(p["Q2"], Q)
        realized[well] = requested[well] - min(max(d, 0), requested[well])
    R = sum(realized.values())
    Z = (R-600)/20
    oc = DATA["layer2"]["FOPT"]["coefficients"]
    FOPT = oc["intercept"] + sum(oc[f"r{j}"]*(realized[w]-80)/20
                                    for j, w in enumerate(WELLS, 1))
    FOPT += oc["Z2"]*interpolate(p["Z2"], Z)
    wc = DATA["layer2"]["FWIT"]["coefficients"]
    FWIT = wc["intercept"] + wc["Z"]*Z
    return realized, R, FOPT, FWIT


def solve(epsilon):
    m, q, r, regimes = build(epsilon)
    result = m.solve()
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(result.status, "error")
    answer = {"status": status, "epsilon_FWIT": epsilon,
              "requested": None, "realized": None, "R": None,
              "FOPT": None, "FWIT": None, "solver_gap": None, "regimes": None}
    if result.x is not None:
        requested = {w: float(result.x[i]) for w, i in q.items()}
        realized, R, FOPT, FWIT = evaluate(requested)
        answer.update(requested=requested, realized=realized, R=R,
                      FOPT=FOPT, FWIT=FWIT,
                      solver_gap=float(result.mip_gap) if result.mip_gap is not None else None,
                      regimes={w: int(round(result.x[i])) for w, i in regimes.items()})
        if FWIT > epsilon + 1e-4 or any(abs(realized[w]-result.x[i]) > 1e-5
                                       for w, i in r.items()):
            answer["status"] = "error"
            answer["error"] = "Independent evaluation disagrees with MILP solution"
    if status == "error" and "error" not in answer:
        answer["error"] = result.message
    return answer


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    try:
        answer = solve(args.epsilon)
    except Exception as exc:
        answer = {"status": "error", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "regimes": None, "error": str(exc)}
    args.output.write_text(json.dumps(answer, indent=2, allow_nan=False) + "\n")
    if answer["status"] == "error":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
