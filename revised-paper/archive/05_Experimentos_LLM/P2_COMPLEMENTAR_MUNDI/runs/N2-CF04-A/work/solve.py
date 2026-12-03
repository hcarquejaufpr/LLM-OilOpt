#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 instance."""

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
        self.vars = []
        self.rows = []

    def var(self, name, lb=-math.inf, ub=math.inf, binary=False):
        j = len(self.vars)
        self.vars.append({"name": name, "lb": lb, "ub": ub, "integer": int(binary)})
        return j

    def row(self, name, terms, lb=-math.inf, ub=math.inf):
        terms = {str(k): float(v) for k, v in terms.items() if v != 0}
        self.rows.append({"name": name, "terms": terms, "lb": lb, "ub": ub})

    def eq(self, name, terms, rhs=0):
        self.row(name, terms, rhs, rhs)


def pwl(m, name, argument, nodes, values):
    """Disaggregated multiple-choice graph; t[k] is local segment fraction."""
    out = m.var(name)
    segments = len(nodes) - 1
    b = [m.var(f"{name}_segment_{k}", 0, 1, True) for k in range(segments)]
    t = [m.var(f"{name}_fraction_{k}", 0, 1) for k in range(segments)]
    m.eq(f"{name}_one_segment", {j: 1 for j in b}, 1)
    for k in range(segments):
        m.row(f"{name}_fraction_link_{k}", {t[k]: 1, b[k]: -1}, ub=0)
    m.eq(f"{name}_argument", {argument: 1, **{b[k]: -nodes[k] for k in range(segments)},
                                 **{t[k]: -(nodes[k + 1] - nodes[k]) for k in range(segments)}})
    m.eq(f"{name}_value", {out: 1, **{b[k]: -values[k] for k in range(segments)},
                              **{t[k]: -(values[k + 1] - values[k]) for k in range(segments)}})
    return out


def build_model():
    m = Model()
    fixed = DATA["decision_variables"]["fixed"]
    domains = DATA["decision_variables"]["domains"]
    q = {}
    r = {}
    for w in WELLS:
        lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
        q[w] = m.var(f"q_{w}", lo, hi)
        r[w] = m.var(f"r_{w}")
    m.row("requested_capacity", {j: 1 for j in q.values()}, ub=DATA["decision_variables"]["capacity_requested"])
    R = m.var("R")
    m.eq("R_definition", {R: 1, **{j: -1 for j in r.values()}})
    Q = m.var("Q")
    m.eq("Q_definition", {Q: 20, **{j: -1 for j in q.values()}}, -600)
    Z = m.var("Z")
    m.eq("Z_definition", {Z: 20, R: -1}, -600)
    own = m.var("own_INJECT3")
    m.eq("own_INJECT3_definition", {own: 20, q["INJECT3"]: -1}, -80)
    # The public tables specify nodes and values; never evaluate a square here.
    tables = DATA["pwl_functions"]
    own2 = pwl(m, "own2_INJECT3", own, tables["own2_INJECT3"]["nodes"], tables["own2_INJECT3"]["values"])
    Q2 = pwl(m, "Q2", Q, tables["Q2"]["nodes"], tables["Q2"]["values"])
    Z2 = pwl(m, "Z2", Z, tables["Z2"]["nodes"], tables["Z2"]["values"])

    # Bounds here supply valid disjunctive M constants only. They are not rows.
    # The +1 margin also covers decimal serialization and rounding in the public bounds.
    for w in WELLS:
        coeff = DATA["layer1_deficit_models"][w]
        if not coeff:
            m.eq(f"realized_{w}", {r[w]: 1, q[w]: -1})
            continue
        d = m.var(f"deficit_{w}")
        terms = {d: 1}
        for key, j in (("own", q[w]), ("Q", Q), ("own2", own2), ("Q2", Q2)):
            if key in coeff:
                if key == "own":
                    # own_i = (q_i-80)/20, substituted linearly.
                    terms[j] = terms.get(j, 0) - coeff[key] / 20
                else:
                    terms[j] = terms.get(j, 0) - coeff[key]
        rhs = coeff.get("intercept", 0) - coeff.get("own", 0) * 4
        m.eq(f"deficit_definition_{w}", terms, rhs)
        L, U = DATA["deficit_bounds"][w]
        L, U = min(-1.0, L - 1), max(1.0, U + 1)
        a = m.var(f"clipped_deficit_{w}", 0)
        h = m.var(f"positive_deficit_{w}", 0, 1, True)
        m.row(f"clip_lower_{w}", {a: 1, d: -1}, lb=0)
        m.row(f"clip_upper_zero_{w}", {a: 1, h: -U}, ub=0)
        m.row(f"clip_upper_deficit_{w}", {a: 1, d: -1, h: -L}, ub=-L)
        m.eq(f"realized_{w}", {r[w]: 1, q[w]: -1, a: 1})

    ext = DATA["experimental_extension"]
    regimes = {}
    T = ext["regime_threshold"]
    for w in ext["wells"]:
        lo, hi = domains[w]
        y = m.var(f"regime_{w}", 0, 1, True)
        regimes[w] = y
        m.row(f"regime_upper_{w}", {q[w]: 1, y: -(hi - T)}, ub=T)
        m.row(f"regime_lower_{w}", {q[w]: 1, y: -(T - lo)}, lb=lo)
    m.row("regime_group_capacity", {q[w]: 1 for w in ext["wells"]}, ub=ext["group_capacity"])
    m.row("regime_high_limit", {j: 1 for j in regimes.values()}, ub=ext["max_high_regimes"])

    fopt = m.var("FOPT")
    co = DATA["layer2"]["FOPT"]["coefficients"]
    terms = {fopt: 1, Z2: -co["Z2"]}
    for i, w in enumerate(WELLS, 1):
        terms[r[w]] = -co[f"r{i}"] / 20
    m.eq("FOPT_definition", terms, co["intercept"] - sum(co[f"r{i}"] * 4 for i in range(1, 9)))
    fwit = m.var("FWIT")
    cw = DATA["layer2"]["FWIT"]["coefficients"]
    m.eq("FWIT_definition", {fwit: 1, Z: -cw["Z"]}, cw["intercept"])
    m.row("epsilon_FWIT", {fwit: 1}, ub="epsilon_FWIT")
    return m, {"q": q, "r": r, "R": R, "FOPT": fopt, "FWIT": fwit, "regimes": regimes}


def solve(epsilon):
    m, idx = build_model()
    rr, cc, vv, lows, highs = [], [], [], [], []
    for i, row in enumerate(m.rows):
        for j, v in row["terms"].items():
            rr.append(i); cc.append(int(j)); vv.append(v)
        lows.append(row["lb"])
        highs.append(epsilon if row["ub"] == "epsilon_FWIT" else row["ub"])
    A = coo_matrix((vv, (rr, cc)), shape=(len(m.rows), len(m.vars))).tocsr()
    c = np.zeros(len(m.vars))
    c[idx["FOPT"]] = -1
    result = milp(c, integrality=np.array([v["integer"] for v in m.vars]),
                  bounds=Bounds([v["lb"] for v in m.vars], [v["ub"] for v in m.vars]),
                  constraints=LinearConstraint(A, lows, highs),
                  options={"mip_rel_gap": 1e-9})
    status = {0: "optimal", 1: "limit_reached", 2: "infeasible", 3: "unbounded", 4: "solver_error"}.get(result.status, "solver_error")
    out = {"status": status, "epsilon_FWIT": epsilon, "requested": None, "realized": None,
           "R": None, "FOPT": None, "FWIT": None, "solver_gap": None, "regimes": None}
    if result.x is not None:
        x = result.x
        out.update(requested={w: float(x[j]) for w, j in idx["q"].items()},
                   realized={w: float(x[j]) for w, j in idx["r"].items()},
                   R=float(x[idx["R"]]), FOPT=float(x[idx["FOPT"]]), FWIT=float(x[idx["FWIT"]]),
                   regimes={w: int(round(x[j])) for w, j in idx["regimes"].items()})
    if getattr(result, "mip_gap", None) is not None:
        out["solver_gap"] = float(result.mip_gap)
    if status != "optimal":
        out["solver_message"] = result.message
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    try:
        outcome = solve(args.epsilon)
    except Exception as exc:
        outcome = {"status": "error", "epsilon_FWIT": args.epsilon, "requested": None,
                   "realized": None, "R": None, "FOPT": None, "FWIT": None,
                   "solver_gap": None, "regimes": None, "error": str(exc)}
    args.output.write_text(json.dumps(outcome, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
