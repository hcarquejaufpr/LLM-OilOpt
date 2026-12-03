#!/usr/bin/env python3
"""Exact mixed-integer formulation of the public P2 PWL surrogate."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
PROBLEM = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.lo, self.hi = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(int(binary))
        return k

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append(dict(terms))
        self.lo.append(lo)
        self.hi.append(hi)

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                if v:
                    ii.append(i); jj.append(j); vv.append(v)
        a = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for j, v in objective.items():
            c[j] = v
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(a, self.lo, self.hi),
                    options={"mip_rel_gap": 1e-9})


def pwl(m, label, x, spec):
    """Disaggregated adjacent-segment convex combination: exact PWL graph."""
    xs, ys = spec["nodes"], spec["values"]
    if len(xs) != len(ys) or len(xs) < 2 or any(b <= a for a, b in zip(xs, xs[1:])):
        raise ValueError(f"Invalid PWL table: {label}")
    y = m.var(label)
    segments = [m.var(f"{label}.segment.{j}", binary=True) for j in range(len(xs)-1)]
    left = [m.var(f"{label}.left.{j}", lo=0) for j in range(len(segments))]
    right = [m.var(f"{label}.right.{j}", lo=0) for j in range(len(segments))]
    m.row({s: 1 for s in segments}, lo=1, hi=1)
    for s, a, b in zip(segments, left, right):
        m.row({a: 1, b: 1, s: -1}, lo=0, hi=0)
    m.row({x: 1, **{a: -xs[j] for j, a in enumerate(left)},
           **{b: -xs[j+1] for j, b in enumerate(right)}}, lo=0, hi=0)
    m.row({y: 1, **{a: -ys[j] for j, a in enumerate(left)},
           **{b: -ys[j+1] for j, b in enumerate(right)}}, lo=0, hi=0)
    return y


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    dv = p["decision_variables"]
    q = {}
    for w in wells:
        if w in dv["fixed"]:
            value = dv["fixed"][w]
            q[w] = m.var(f"q.{w}", value, value)
        else:
            q[w] = m.var(f"q.{w}", *dv["domains"][w])
    m.row({j: 1 for j in q.values()}, hi=dv["capacity_requested"])
    Q = m.var("Q")
    m.row({Q: 20, **{j: -1 for j in q.values()}}, lo=-600, hi=-600)
    own = {}
    for w in wells:
        own[w] = m.var(f"own.{w}")
        m.row({own[w]: 20, q[w]: -1}, lo=-80, hi=-80)
    own2 = pwl(m, "own2_INJECT3", own["INJECT3"], p["pwl_functions"]["own2_INJECT3"])
    Q2 = pwl(m, "Q2", Q, p["pwl_functions"]["Q2"])
    r = {}
    for w in wells:
        coeff = p["layer1_deficit_models"][w]
        if not coeff:
            r[w] = m.var(f"r.{w}")
            m.row({r[w]: 1, q[w]: -1}, lo=0, hi=0)
            continue
        d = m.var(f"deficit.{w}")
        expr = {d: 1, own[w]: -coeff.get("own", 0), Q: -coeff.get("Q", 0)}
        if w == "INJECT3":
            expr[own2] = -coeff["own2"]
            expr[Q2] = -coeff["Q2"]
        m.row(expr, lo=coeff.get("intercept", 0), hi=coeff.get("intercept", 0))
        dlo, dhi = p["deficit_bounds"][w]
        qlo = dv["fixed"].get(w, dv["domains"].get(w, [None])[0])
        if not dhi < qlo:
            raise ValueError(f"Cannot certify upper clipping inactive for {w}")
        # This validation uses auxiliary bounds only to certify the clipping
        # simplification and derive M; d itself has no imposed bounds.
        t = m.var(f"clipped_deficit.{w}", lo=0)
        z = m.var(f"positive_deficit.{w}", binary=True)
        m.row({t: 1, d: -1}, lo=0)              # t >= d
        m.row({t: 1, z: -dhi}, hi=0)             # t <= M+ z
        m.row({t: 1, d: -1, z: -dlo}, hi=-dlo)  # t <= d + M- (1-z)
        r[w] = m.var(f"r.{w}")
        m.row({r[w]: 1, q[w]: -1, t: 1}, lo=0, hi=0)
    R = m.var("R")
    m.row({R: 1, **{j: -1 for j in r.values()}}, lo=0, hi=0)
    Z = m.var("Z")
    m.row({Z: 20, R: -1}, lo=-600, hi=-600)
    Z2 = pwl(m, "Z2", Z, p["pwl_functions"]["Z2"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    fopt = m.var("FOPT")
    fterms = {fopt: 1, Z2: -fc["Z2"]}
    constant = fc["intercept"]
    for i, w in enumerate(wells, 1):
        beta = fc[f"r{i}"] / 20
        fterms[r[w]] = -beta
        constant -= 80 * beta
    m.row(fterms, lo=constant, hi=constant)
    wc = p["layer2"]["FWIT"]["coefficients"]
    fwit = m.var("FWIT")
    m.row({fwit: 1, Z: -wc["Z"]}, lo=wc["intercept"], hi=wc["intercept"])
    m.row({fwit: 1}, hi=epsilon)
    regime = {}
    if "experimental_extension" in p:
        ext = p["experimental_extension"]
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            regime[w] = m.var(f"regime.{w}", binary=True)
            lo, hi = dv["domains"][w]
            # y=0 => q<=T; y=1 => q>=T; equality admits both.
            m.row({q[w]: 1, regime[w]: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, regime[w]: -(threshold-lo)}, lo=lo)
        m.row({j: 1 for j in regime.values()}, hi=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    return m, {"q": q, "r": r, "R": R, "FOPT": fopt, "FWIT": fwit, "regime": regime}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epsilon", type=float, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error("epsilon must be finite")
    p = json.loads(PROBLEM.read_text())
    m, v = build(p, args.epsilon)
    result = m.solve({v["FOPT"]: -1})
    if result.x is None or result.status != 0:
        raise RuntimeError(f"MILP did not prove optimality: {result.message}")
    x = result.x
    solution = {
        "status": "optimal", "epsilon_FWIT": args.epsilon,
        "requested": {w: float(x[j]) for w, j in v["q"].items()},
        "realized": {w: float(x[j]) for w, j in v["r"].items()},
        "R": float(x[v["R"]]), "FOPT": float(x[v["FOPT"]]),
        "FWIT": float(x[v["FWIT"]]), "solver_gap": float(result.mip_gap),
    }
    if v["regime"]:
        solution["regimes"] = {w: int(round(x[j])) for w, j in v["regime"].items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(solution, indent=2) + "\n")


if __name__ == "__main__":
    main()
