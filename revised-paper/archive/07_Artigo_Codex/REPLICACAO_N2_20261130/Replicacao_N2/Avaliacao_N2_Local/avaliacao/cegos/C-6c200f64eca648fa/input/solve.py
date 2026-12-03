#!/usr/bin/env python3
"""Exact MILP for the public P2 problem (SciPy/HiGHS)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


SOURCE = Path(__file__).resolve().parent / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer = [], [], [], []
        self.rows, self.low, self.high = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lo)
        self.ub.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append(terms)
        self.low.append(lo)
        self.high.append(hi)

    def eq(self, terms, rhs=0):
        self.row(terms, rhs, rhs)

    def pwl(self, label, x, nodes, values):
        """Union of closed interpolation segments, with shared endpoints."""
        v = self.var(label)
        segments, fractions = [], []
        for j in range(len(nodes) - 1):
            b = self.var(f"{label}.segment.{j}", binary=True)
            t = self.var(f"{label}.fraction.{j}", lo=0)
            self.row({t: 1, b: -1}, hi=0)
            segments.append(b)
            fractions.append(t)
        self.eq({b: 1 for b in segments}, 1)
        xrow = {x: 1}
        vrow = {v: 1}
        for j, (b, t) in enumerate(zip(segments, fractions)):
            xrow[b] = -nodes[j]
            xrow[t] = -(nodes[j + 1] - nodes[j])
            vrow[b] = -values[j]
            vrow[t] = -(values[j + 1] - values[j])
        self.eq(xrow)
        self.eq(vrow)
        return v

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                if value:
                    rr.append(i)
                    cc.append(j)
                    vv.append(value)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for j, coef in objective.items():
            c[j] = coef
        result = milp(c, integrality=np.array(self.integer),
                      bounds=Bounds(self.lb, self.ub),
                      constraints=LinearConstraint(matrix, self.low, self.high),
                      options={"mip_rel_gap": 1e-9})
        return result


def interpolate(x, nodes, values):
    for j in range(len(nodes) - 1):
        if x <= nodes[j + 1] + 1e-7:
            t = (x - nodes[j]) / (nodes[j + 1] - nodes[j])
            return values[j] + t * (values[j + 1] - values[j])
    raise ValueError("PWL argument outside public nodes")


def evaluate(data, requested):
    wells = data["wells"]
    qsum = sum(requested.values())
    Q = (qsum - 600) / 20
    p = data["pwl_functions"]
    own3 = (requested["INJECT3"] - 80) / 20
    features = {
        "own2": interpolate(own3, **{k: p["own2_INJECT3"][k] for k in ("nodes", "values")}),
        "Q2": interpolate(Q, p["Q2"]["nodes"], p["Q2"]["values"]),
    }
    realized = {}
    for well in wells:
        spec = data["layer1_deficit_models"][well]
        own = (requested[well] - 80) / 20
        d = sum(coef * {"intercept": 1, "Q": Q, "own": own,
                        "own2": features["own2"], "Q2": features["Q2"]}[key]
                for key, coef in spec.items())
        realized[well] = requested[well] - min(max(d, 0), requested[well])
    R = sum(realized.values())
    Z = (R - 600) / 20
    z2 = interpolate(Z, p["Z2"]["nodes"], p["Z2"]["values"])
    fc = data["layer2"]["FOPT"]["coefficients"]
    FOPT = fc["intercept"] + sum(fc[f"r{i}"] * (realized[w] - 80) / 20
                                   for i, w in enumerate(wells, 1)) + fc["Z2"] * z2
    wc = data["layer2"]["FWIT"]["coefficients"]
    FWIT = wc["intercept"] + wc["Z"] * Z
    return realized, R, FOPT, FWIT


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    domains = data["decision_variables"]["domains"]
    fixed = data["decision_variables"]["fixed"]
    q = {w: m.var("q." + w, *(domains[w] if w in domains else (fixed[w], fixed[w])))
         for w in wells}
    r = {w: m.var("r." + w) for w in wells}
    m.row({j: 1 for j in q.values()}, hi=data["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{j: -1 for j in q.values()}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    p = data["pwl_functions"]
    own2 = m.pwl("own2.INJECT3", own3, p["own2_INJECT3"]["nodes"], p["own2_INJECT3"]["values"])
    Q2 = m.pwl("Q2", Q, p["Q2"]["nodes"], p["Q2"]["values"])
    for w in wells:
        spec = data["layer1_deficit_models"][w]
        if not spec:
            m.eq({r[w]: 1, q[w]: -1})
            continue
        d = m.var("deficit." + w)
        row = {d: 1, Q: -spec.get("Q", 0), Q2: -spec.get("Q2", 0),
               own2: -spec.get("own2", 0)}
        if "own" in spec:
            row[q[w]] = -spec["own"] / 20
        m.eq(row, spec.get("intercept", 0) - 4 * spec.get("own", 0))
        L, U = data["deficit_bounds"][w]
        # U < minimum requested rate, hence min(max(d,0),q)=max(d,0).
        if not U < (domains[w][0] if w in domains else fixed[w]):
            raise ValueError("Public deficit bound does not justify clipping reduction")
        c = m.var("clipped." + w, lo=0)
        s = m.var("positive." + w, binary=True)
        m.row({c: 1, d: -1}, lo=0)
        m.row({c: 1, s: -U}, hi=0)
        m.row({c: 1, d: -1, s: -L}, hi=-L)
        m.eq({r[w]: 1, q[w]: -1, c: 1})
    Z = m.var("Z")
    m.eq({Z: 20, **{j: -1 for j in r.values()}}, -600)
    Z2 = m.pwl("Z2", Z, p["Z2"]["nodes"], p["Z2"]["values"])
    wc = data["layer2"]["FWIT"]["coefficients"]
    m.row({Z: wc["Z"] / 1e6}, hi=(epsilon - wc["intercept"]) / 1e6)
    ext = data["experimental_extension"]
    y = {}
    threshold = ext["regime_threshold"]
    for w in ext["wells"]:
        lo, hi = domains[w]
        y[w] = m.var("regime." + w, binary=True)
        m.row({q[w]: 1, y[w]: -(hi - threshold)}, hi=threshold)
        m.row({q[w]: 1, y[w]: -(threshold - lo)}, lo=lo)
    m.row({j: 1 for j in y.values()}, hi=ext["max_high_regimes"])
    m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    fc = data["layer2"]["FOPT"]["coefficients"]
    objective = {r[w]: -fc[f"r{i}"] / 20000 for i, w in enumerate(wells, 1)}
    objective[Z2] = -fc["Z2"] / 1000
    return m, objective, q, r, y


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    result = {"status": "error", "epsilon_FWIT": args.epsilon if math.isfinite(args.epsilon) else None, "requested": None,
              "realized": None, "R": None, "FOPT": None, "FWIT": None,
              "solver_gap": None, "regimes": None}
    try:
        if not math.isfinite(args.epsilon):
            raise ValueError("epsilon must be finite")
        data = json.loads(SOURCE.read_text())
        model, obj, q, r, y = build(data, args.epsilon)
        sol = model.solve(obj)
        result["status"] = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded"}.get(sol.status, "error")
        result["solver_message"] = sol.message
        if sol.x is not None:
            requested = {w: float(sol.x[i]) for w, i in q.items()}
            realized, R, FOPT, FWIT = evaluate(data, requested)
            result.update(requested=requested, realized=realized, R=R, FOPT=FOPT,
                          FWIT=FWIT, solver_gap=float(sol.mip_gap) if hasattr(sol, "mip_gap") else None,
                          regimes={w: int(round(sol.x[i])) for w, i in y.items()})
            result["max_realized_residual"] = max(abs(realized[w] - sol.x[r[w]]) for w in r)
            domains = data["decision_variables"]["domains"]
            ext = data["experimental_extension"]
            violations = [result["max_realized_residual"],
                          max(0, sum(requested.values()) - data["decision_variables"]["capacity_requested"]),
                          max(0, FWIT - args.epsilon),
                          max(0, sum(requested[w] for w in ext["wells"]) - ext["group_capacity"]),
                          max(0, sum(result["regimes"].values()) - ext["max_high_regimes"])]
            for w in data["wells"]:
                lo, hi = domains[w] if w in domains else (data["decision_variables"]["fixed"][w],) * 2
                violations.extend((max(0, lo - requested[w]), max(0, requested[w] - hi)))
            for w, regime in result["regimes"].items():
                violations.append(max(0, requested[w] - ext["regime_threshold"]) if regime == 0
                                  else max(0, ext["regime_threshold"] - requested[w]))
            result["max_validation_violation"] = max(violations)
            if result["status"] == "optimal" and result["max_validation_violation"] > 1e-5:
                result["status"] = "error"
                result["error"] = "Independent public-function validation failed"
    except Exception as exc:
        result["status"] = "error"
        result["error"] = str(exc)
    Path(args.output).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if result["status"] != "optimal":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
