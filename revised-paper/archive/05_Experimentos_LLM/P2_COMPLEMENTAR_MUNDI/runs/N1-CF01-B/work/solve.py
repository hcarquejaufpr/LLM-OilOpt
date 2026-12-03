#!/usr/bin/env python3
"""Exact MILP for the public P2 problem; SciPy/HiGHS is the MILP solver."""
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
        self.names, self.lo, self.hi, self.integral, self.cost = [], [], [], [], []
        self.rows, self.clo, self.chi = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        j = len(self.names)
        self.names.append(name)
        self.lo.append(0.0 if binary else lo)
        self.hi.append(1.0 if binary else hi)
        self.integral.append(1 if binary else 0)
        self.cost.append(0.0)
        return j

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({j: a for j, a in terms.items() if a})
        self.clo.append(lo)
        self.chi.append(hi)

    def eq(self, terms, value):
        self.row(terms, value, value)

    def pwl(self, label, argument, nodes, values):
        """One active segment, with a continuous fraction in [0,1]."""
        y = self.var(label)
        bs = [self.var(f"{label}.segment.{j}", binary=True)
              for j in range(len(nodes) - 1)]
        ts = [self.var(f"{label}.fraction.{j}", lo=0, hi=1)
              for j in range(len(nodes) - 1)]
        self.eq({j: 1 for j in bs}, 1)
        for b, t in zip(bs, ts):
            self.row({t: 1, b: -1}, hi=0)
        xrow = {argument: 1}
        yrow = {y: 1}
        for j, (b, t) in enumerate(zip(bs, ts)):
            xrow[b] = -nodes[j]
            xrow[t] = -(nodes[j + 1] - nodes[j])
            yrow[b] = -values[j]
            yrow[t] = -(values[j + 1] - values[j])
        self.eq(xrow, 0)
        self.eq(yrow, 0)
        return y

    def solve(self):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, a in row.items():
                rr.append(i)
                cc.append(j)
                vv.append(a)
        mat = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.array(self.cost), integrality=np.array(self.integral),
                    bounds=Bounds(self.lo, self.hi),
                    constraints=LinearConstraint(mat, self.clo, self.chi),
                    options={"mip_rel_gap": 1e-9})


def interpolate(x, table):
    xs, ys = table["nodes"], table["values"]
    if x < xs[0] - 1e-6 or x > xs[-1] + 1e-6:
        raise ValueError("Solver point outside public interpolation nodes")
    for j in range(len(xs) - 1):
        if x <= xs[j + 1]:
            return ys[j] + (ys[j + 1] - ys[j]) * (x - xs[j]) / (xs[j + 1] - xs[j])
    return ys[-1]


def evaluate(p, q):
    wells = p["wells"]
    Q = (sum(q.values()) - 600) / 20
    r = {}
    for w in wells:
        m = p["layer1_deficit_models"][w]
        own = (q[w] - 80) / 20
        d = m.get("intercept", 0) + m.get("own", 0) * own + m.get("Q", 0) * Q
        if "own2" in m:
            d += m["own2"] * interpolate(own, p["pwl_functions"]["own2_INJECT3"])
        if "Q2" in m:
            d += m["Q2"] * interpolate(Q, p["pwl_functions"]["Q2"])
        r[w] = q[w] - min(max(d, 0), q[w])
    R = sum(r.values())
    Z = (R - 600) / 20
    f = p["layer2"]["FOPT"]["coefficients"]
    FOPT = f["intercept"] + sum(f[f"r{i}"] * (r[w] - 80) / 20
                                 for i, w in enumerate(wells, 1))
    FOPT += f["Z2"] * interpolate(Z, p["pwl_functions"]["Z2"])
    g = p["layer2"]["FWIT"]["coefficients"]
    FWIT = g["intercept"] + g["Z"] * Z
    return r, R, FOPT, FWIT


def build(p, epsilon):
    m = MILP()
    wells = p["wells"]
    fixed = p["decision_variables"]["fixed"]
    domains = p["decision_variables"]["domains"]
    q = {}
    for w in wells:
        a, b = (fixed[w], fixed[w]) if w in fixed else domains[w]
        q[w] = m.var(f"q.{w}", a, b)
    m.row({v: 1 for v in q.values()}, hi=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own = {}
    for w in wells:
        own[w] = m.var(f"own.{w}")
        m.eq({own[w]: 20, q[w]: -1}, -80)
    tables = p["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", own["INJECT3"],
                 tables["own2_INJECT3"]["nodes"], tables["own2_INJECT3"]["values"])
    Q2 = m.pwl("Q2", Q, tables["Q2"]["nodes"], tables["Q2"]["values"])

    r = {}
    for w in wells:
        spec = p["layer1_deficit_models"][w]
        d = m.var(f"deficit.{w}")
        drow = {d: 1}
        for key, variable in (("own", own[w]), ("Q", Q), ("own2", own2), ("Q2", Q2)):
            if key in spec:
                drow[variable] = drow.get(variable, 0) - spec[key]
        m.eq(drow, spec.get("intercept", 0))
        lower, upper = p["deficit_bounds"][w]
        # Supplied bounds determine valid M; no bounds are placed on d itself.
        negative_m = max(0, -lower) + 1e-8
        positive_m = max(0, upper) + 1e-8
        active = m.var(f"positive_deficit.{w}", binary=True)
        t = m.var(f"clipped_deficit.{w}", lo=0)
        m.row({t: 1, d: -1}, lo=0)
        m.row({t: 1, d: -1, active: negative_m}, hi=negative_m)
        m.row({t: 1, active: -positive_m}, hi=0)
        # All public upper deficit bounds are below the corresponding q lower
        # bounds, so min(max(d,0),q) = max(d,0) throughout the public domain.
        q_lower = fixed[w] if w in fixed else domains[w][0]
        if upper >= q_lower:
            raise ValueError(f"Upper clipping cannot be eliminated for {w}")
        r[w] = m.var(f"r.{w}", lo=0)
        m.eq({r[w]: 1, q[w]: -1, t: 1}, 0)

    R = m.var("R")
    m.eq({R: 1, **{v: -1 for v in r.values()}}, 0)
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, tables["Z2"]["nodes"], tables["Z2"]["values"])
    FOPT = m.var("FOPT")
    fc = p["layer2"]["FOPT"]["coefficients"]
    frow = {FOPT: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        frow[r[w]] = -fc[f"r{i}"] / 20
    m.eq(frow, fc["intercept"] - sum(fc[f"r{i}"] * 4 for i in range(1, 9)))
    FWIT = m.var("FWIT")
    gc = p["layer2"]["FWIT"]["coefficients"]
    m.eq({FWIT: 1, Z: -gc["Z"]}, gc["intercept"])
    m.row({FWIT: 1}, hi=epsilon)
    m.cost[FOPT] = -1

    regimes = {}
    if "experimental_extension" in p:
        e = p["experimental_extension"]
        threshold = e["regime_threshold"]
        for w in e["wells"]:
            y = m.var(f"regime.{w}", binary=True)
            regimes[w] = y
            lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
            m.row({q[w]: 1, y: -(threshold - lo)}, lo=lo)
            m.row({q[w]: 1, y: -(hi - threshold)}, hi=threshold)
        m.row({y: 1 for y in regimes.values()}, hi=e["max_high_regimes"])
        m.row({q[w]: 1 for w in e["wells"]}, hi=e["group_capacity"])
    return m, q, r, R, FOPT, FWIT, regimes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epsilon", type=float, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error("epsilon must be finite")
    p = json.loads(DATA.read_text())
    model, qv, rv, Rv, Fv, Wv, yv = build(p, args.epsilon)
    result = model.solve()
    if result.x is None or result.status != 0:
        raise RuntimeError(f"MILP failed: {result.message}")
    q = {w: float(result.x[j]) for w, j in qv.items()}
    r, R, FOPT, FWIT = evaluate(p, q)
    if max(abs(r[w] - result.x[rv[w]]) for w in p["wells"]) > 1e-4:
        raise RuntimeError("Solution violates the public realized function")
    if abs(FOPT - result.x[Fv]) > 1e-2 or abs(FWIT - result.x[Wv]) > 1e-2:
        raise RuntimeError("Solution violates the public objectives")
    if FWIT > args.epsilon + 1e-5:
        raise RuntimeError("Solution violates epsilon")
    output = {"status": "optimal", "epsilon_FWIT": args.epsilon,
              "requested": q, "realized": r, "R": R, "FOPT": FOPT,
              "FWIT": FWIT, "solver_gap": float(result.mip_gap)}
    if yv:
        output["regimes"] = {w: int(round(result.x[j])) for w, j in yv.items()}
    args.output.write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
