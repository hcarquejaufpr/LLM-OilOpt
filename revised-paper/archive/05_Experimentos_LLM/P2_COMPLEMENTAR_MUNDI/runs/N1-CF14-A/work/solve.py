#!/usr/bin/env python3
"""Exact MILP for the public P2 problem. Requires scipy and numpy."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.lower, self.upper, self.row_names = [], [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lo)
        self.ub.append(1.0 if binary else hi)
        self.integrality.append(1 if binary else 0)
        return i

    def row(self, name, terms, lo=-math.inf, hi=math.inf):
        self.row_names.append(name)
        self.rows.append({int(k): float(v) for k, v in terms.items() if v})
        self.lower.append(float(lo))
        self.upper.append(float(hi))

    def eq(self, name, terms, rhs=0.0):
        self.row(name, terms, rhs, rhs)

    def matrix(self):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                ii.append(i)
                jj.append(j)
                vv.append(value)
        return coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()


def pwl(model, key, x, spec):
    nodes, values = spec["nodes"], spec["values"]
    assert len(nodes) == len(values) and len(nodes) >= 2
    assert all(b > a for a, b in zip(nodes, nodes[1:]))
    f = model.var("pwl_" + key)
    ys, ts = [], []
    for j in range(len(nodes) - 1):
        ys.append(model.var(f"segment_{key}_{j}", binary=True))
        ts.append(model.var(f"fraction_{key}_{j}", 0, 1))
        model.row(f"fraction_link_{key}_{j}", {ts[-1]: 1, ys[-1]: -1}, hi=0)
    model.eq("one_segment_" + key, {y: 1 for y in ys}, 1)
    xr, fr = {x: 1}, {f: 1}
    for j, (y, t) in enumerate(zip(ys, ts)):
        xr[y] = -nodes[j]
        xr[t] = -(nodes[j + 1] - nodes[j])
        fr[y] = -values[j]
        fr[t] = -(values[j + 1] - values[j])
    model.eq("argument_" + key, xr)
    model.eq("value_" + key, fr)
    return f


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    dv = data["decision_variables"]
    q = {}
    for w in wells:
        if w in dv["fixed"]:
            v = dv["fixed"][w]
            q[w] = m.var("q_" + w, v, v)
        else:
            lo, hi = dv["domains"][w]
            q[w] = m.var("q_" + w, lo, hi)
    m.row("requested_capacity", {v: 1 for v in q.values()}, hi=dv["capacity_requested"])
    Q = m.var("Q")
    m.eq("Q_definition", {Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var("own_INJECT3")
    m.eq("own3_definition", {own3: 20, q["INJECT3"]: -1}, -80)
    p = data["pwl_functions"]
    own2 = pwl(m, "own2_INJECT3", own3, p["own2_INJECT3"])
    Q2 = pwl(m, "Q2", Q, p["Q2"])
    r, regimes = {}, {}
    for w in wells:
        r[w] = m.var("r_" + w)
        coef = data["layer1_deficit_models"][w]
        if not coef:
            m.eq("realized_" + w, {r[w]: 1, q[w]: -1})
            continue
        d = m.var("deficit_" + w)
        terms = {d: 1}
        if "own" in coef:
            terms[q[w]] = terms.get(q[w], 0) - coef["own"] / 20
        if "Q" in coef:
            terms[Q] = -coef["Q"]
        if "own2" in coef:
            terms[own2] = -coef["own2"]
        if "Q2" in coef:
            terms[Q2] = -coef["Q2"]
        rhs = coef.get("intercept", 0) - 4 * coef.get("own", 0)
        m.eq("deficit_definition_" + w, terms, rhs)
        c = m.var("clipped_deficit_" + w, 0)
        b = m.var("positive_deficit_" + w, binary=True)
        regimes[w] = b
        L, U = data["deficit_bounds"][w]
        # c=max(d,0). Public bounds certify U<min(q), so min(c,q)=c.
        assert L <= 0 <= U and U < (dv["fixed"].get(w) or dv["domains"][w][0])
        m.row("clip_lower_" + w, {c: 1, d: -1}, lo=0)
        m.row("clip_upper_zero_" + w, {c: 1, b: -U}, hi=0)
        m.row("clip_upper_deficit_" + w, {c: 1, d: -1, b: -L}, hi=-L)
        m.eq("realized_" + w, {r[w]: 1, q[w]: -1, c: 1})
    Z = m.var("Z")
    m.eq("Z_definition", {Z: 20, **{v: -1 for v in r.values()}}, -600)
    Z2 = pwl(m, "Z2", Z, p["Z2"])
    fopt = m.var("FOPT")
    fc = data["layer2"]["FOPT"]["coefficients"]
    frow = {fopt: 1, Z2: -fc["Z2"]}
    intercept = fc["intercept"]
    for i, w in enumerate(wells, 1):
        beta = fc[f"r{i}"]
        frow[r[w]] = -beta / 20
        intercept -= 4 * beta
    m.eq("FOPT_definition", frow, intercept)
    fwit = m.var("FWIT")
    wc = data["layer2"]["FWIT"]["coefficients"]
    m.eq("FWIT_definition_scaled", {fwit: 1e-6, Z: -wc["Z"] * 1e-6}, wc["intercept"] * 1e-6)
    m.row("epsilon_FWIT_scaled", {fwit: 1e-6}, hi=epsilon * 1e-6)
    return m, q, r, regimes, fopt, fwit


def interpolate(x, spec):
    nodes, values = spec["nodes"], spec["values"]
    if x < nodes[0] - 1e-7 or x > nodes[-1] + 1e-7:
        raise ValueError("PWL argument outside public nodes")
    x = min(max(x, nodes[0]), nodes[-1])
    for j in range(len(nodes) - 1):
        if x <= nodes[j + 1]:
            t = (x - nodes[j]) / (nodes[j + 1] - nodes[j])
            return values[j] + t * (values[j + 1] - values[j])
    return values[-1]


def evaluate(data, requested):
    Q = (sum(requested.values()) - 600) / 20
    p = data["pwl_functions"]
    actual = {}
    for w, q in requested.items():
        co = data["layer1_deficit_models"][w]
        own = (q - 80) / 20
        d = co.get("intercept", 0) + co.get("own", 0) * own + co.get("Q", 0) * Q
        if "own2" in co:
            d += co["own2"] * interpolate(own, p["own2_INJECT3"])
        if "Q2" in co:
            d += co["Q2"] * interpolate(Q, p["Q2"])
        actual[w] = q - min(max(d, 0), q)
    Z = (sum(actual.values()) - 600) / 20
    fc = data["layer2"]["FOPT"]["coefficients"]
    fopt = fc["intercept"] + sum(fc[f"r{i}"] * (actual[w] - 80) / 20 for i, w in enumerate(data["wells"], 1))
    fopt += fc["Z2"] * interpolate(Z, p["Z2"])
    wc = data["layer2"]["FWIT"]["coefficients"]
    fwit = wc["intercept"] + wc["Z"] * Z
    return actual, fopt, fwit


def export_model(m, data, epsilon):
    return {
        "schema": "p2-exact-milp-v1", "source_sha256": hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        "epsilon_FWIT": epsilon, "objective": {"sense": "maximize", "variable": "FOPT"},
        "variables": [{"name": n, "lower": None if not math.isfinite(l) else l,
                       "upper": None if not math.isfinite(u) else u, "binary": bool(k)}
                      for n, l, u, k in zip(m.names, m.lb, m.ub, m.integrality)],
        "constraints": [{"name": n, "terms": {m.names[j]: v for j, v in row.items()},
                         "lower": None if not math.isfinite(l) else l,
                         "upper": None if not math.isfinite(u) else u}
                        for n, row, l, u in zip(m.row_names, m.rows, m.lower, m.upper)],
        "source_data": data,
    }


def solve(epsilon):
    data = json.loads(SOURCE.read_text())
    if not math.isfinite(epsilon):
        raise ValueError("epsilon must be finite")
    m, q, r, regimes, fopt, fwit = build(data, epsilon)
    objective = np.zeros(len(m.names))
    objective[fopt] = -1e-5
    result = milp(objective, integrality=np.array(m.integrality),
                  bounds=Bounds(m.lb, m.ub),
                  constraints=LinearConstraint(m.matrix(), m.lower, m.upper),
                  options={"mip_rel_gap": 1e-9})
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "solver_error"}.get(result.status, "solver_error")
    output = {"status": status, "epsilon_FWIT": epsilon, "requested": None,
              "realized": None, "R": None, "FOPT": None, "FWIT": None,
              "solver_gap": None if result.mip_gap is None else float(result.mip_gap)}
    if result.x is not None:
        x = result.x
        requested = {w: float(x[i]) for w, i in q.items()}
        realized, FOPT, FWIT = evaluate(data, requested)
        output.update(requested=requested, realized=realized, R=sum(realized.values()),
                      FOPT=FOPT, FWIT=FWIT,
                      regimes={w: int(round(x[regimes[w]])) if w in regimes else 0 for w in data["wells"]})
        if status == "optimal":
            mismatch = max(max(abs(realized[w] - x[r[w]]) for w in r),
                           abs(FOPT - x[fopt]), abs(FWIT - x[fwit]))
            if mismatch > 1e-4 or FWIT > epsilon + 1e-4 or sum(requested.values()) > data["decision_variables"]["capacity_requested"] + 1e-6:
                output["status"] = "verification_error"
                output["verification_max_error"] = mismatch
    return output, m, data


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    try:
        output, _, _ = solve(args.epsilon)
    except Exception as exc:
        output = {"status": "error", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None, "FOPT": None,
                  "FWIT": None, "solver_gap": None, "error": str(exc)}
    Path(args.output).write_text(json.dumps(output, indent=2) + "\n")
    print(output["status"])


if __name__ == "__main__":
    main()
