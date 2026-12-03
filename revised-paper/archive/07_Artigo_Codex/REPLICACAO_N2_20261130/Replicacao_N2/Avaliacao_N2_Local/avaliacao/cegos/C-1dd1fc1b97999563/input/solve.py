#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 mathematical model."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class Builder:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality, self.rows = [], [], [], [], []

    def var(self, name, lb=-np.inf, ub=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lb)
        self.ub.append(1 if binary else ub)
        self.integrality.append(int(binary))
        return i

    def eq(self, terms, rhs):
        self.rows.append((terms, rhs, rhs))

    def le(self, terms, rhs):
        self.rows.append((terms, -np.inf, rhs))

    def ge(self, terms, rhs):
        self.rows.append((terms, rhs, np.inf))

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for row, (terms, _, _) in enumerate(self.rows):
            for col, val in terms.items():
                if val:
                    rr.append(row)
                    cc.append(col)
                    vv.append(val)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for i, v in objective.items():
            c[i] = v
        constraints = LinearConstraint(matrix, [r[1] for r in self.rows], [r[2] for r in self.rows])
        return milp(c, integrality=self.integrality,
                    bounds=Bounds(self.lb, self.ub), constraints=constraints,
                    options={"mip_rel_gap": 1e-9})


def pwl(builder, name, x, nodes, values):
    """One selected segment and its within-segment interpolation coordinate."""
    if len(nodes) != len(values) or len(nodes) < 2 or any(b <= a for a, b in zip(nodes, nodes[1:])):
        raise ValueError(f"Invalid PWL nodes for {name}")
    z = builder.var(name)
    selectors = [builder.var(f"{name}_segment_{s}", binary=True) for s in range(len(nodes)-1)]
    coordinates = [builder.var(f"{name}_fraction_{s}", lb=0) for s in range(len(selectors))]
    builder.eq({i: 1 for i in selectors}, 1)
    for t, sel in zip(coordinates, selectors):
        builder.le({t: 1, sel: -1}, 0)
    xr = {x: 1}
    fr = {z: 1}
    for s, (sel, t) in enumerate(zip(selectors, coordinates)):
        xr[sel] = -nodes[s]
        xr[t] = -(nodes[s+1]-nodes[s])
        fr[sel] = -values[s]
        fr[t] = -(values[s+1]-values[s])
    builder.eq(xr, 0)
    builder.eq(fr, 0)
    return z


def interpolate(x, nodes, values):
    if x < nodes[0]-1e-7 or x > nodes[-1]+1e-7:
        raise ValueError("PWL argument outside public nodes")
    for s in range(len(nodes)-1):
        if x <= nodes[s+1]+1e-7:
            return values[s] + (values[s+1]-values[s])*(x-nodes[s])/(nodes[s+1]-nodes[s])
    return values[-1]


def evaluate(public, requested):
    wells = public["wells"]
    total_q = sum(requested.values())
    Q = (total_q-600)/20
    deficits = {}
    realized = {}
    for w in wells:
        cf = public["layer1_deficit_models"][w]
        own = (requested[w]-80)/20
        d = cf.get("intercept", 0) + cf.get("own", 0)*own + cf.get("Q", 0)*Q
        if "own2" in cf:
            spec = public["pwl_functions"]["own2_INJECT3"]
            d += cf["own2"]*interpolate(own, spec["nodes"], spec["values"])
        if "Q2" in cf:
            spec = public["pwl_functions"]["Q2"]
            d += cf["Q2"]*interpolate(Q, spec["nodes"], spec["values"])
        deficits[w] = d
        realized[w] = requested[w]-min(max(d, 0), requested[w])
    R = sum(realized.values())
    Z = (R-600)/20
    spec = public["pwl_functions"]["Z2"]
    c = public["layer2"]["FOPT"]["coefficients"]
    fopt = c["intercept"] + sum(c[f"r{i+1}"]*(realized[w]-80)/20 for i, w in enumerate(wells))
    fopt += c["Z2"]*interpolate(Z, spec["nodes"], spec["values"])
    c = public["layer2"]["FWIT"]["coefficients"]
    fwit = c["intercept"] + c["Z"]*Z
    return realized, deficits, R, fopt, fwit


def run(epsilon):
    p = json.loads(PUBLIC.read_text())
    wells = p["wells"]
    b = Builder()
    q, r = {}, {}
    for w in wells:
        if w in p["decision_variables"]["fixed"]:
            fixed = p["decision_variables"]["fixed"][w]
            q[w] = b.var(f"q_{w}", fixed, fixed)
        else:
            lo, hi = p["decision_variables"]["domains"][w]
            q[w] = b.var(f"q_{w}", lo, hi)
        r[w] = b.var(f"r_{w}")
    b.le({q[w]: 1 for w in wells}, p["decision_variables"]["capacity_requested"])
    Q = b.var("Q")
    b.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = b.var("own_INJECT3")
    b.eq({own3: 20, q["INJECT3"]: -1}, -80)
    spec = p["pwl_functions"]["own2_INJECT3"]
    own2 = pwl(b, "own2_INJECT3", own3, spec["nodes"], spec["values"])
    spec = p["pwl_functions"]["Q2"]
    Q2 = pwl(b, "Q2", Q, spec["nodes"], spec["values"])
    for w in wells:
        cf = p["layer1_deficit_models"][w]
        if not cf:
            b.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d = b.var(f"deficit_{w}")
        terms = {d: 1, Q: -cf.get("Q", 0)}
        if "own" in cf:
            terms[q[w]] = -cf["own"]/20
        if "own2" in cf:
            terms[own2] = -cf["own2"]
        if "Q2" in cf:
            terms[Q2] = -cf["Q2"]
        b.eq(terms, cf.get("intercept", 0)-cf.get("own", 0)*4)
        lower, upper = p["deficit_bounds"][w]
        qmin = p["decision_variables"]["fixed"].get(w, p["decision_variables"]["domains"].get(w, [None])[0])
        if upper >= qmin:
            raise ValueError(f"Public bounds do not establish inactive upper clip for {w}")
        if not lower < 0 < upper:
            raise ValueError(f"Expected sign crossing for {w}")
        clip = b.var(f"positive_deficit_{w}", lb=0)
        positive = b.var(f"positive_deficit_flag_{w}", binary=True)
        b.ge({clip: 1, d: -1}, 0)
        b.le({clip: 1, positive: -upper}, 0)
        b.le({clip: 1, d: -1, positive: -lower}, -lower)
        b.eq({r[w]: 1, q[w]: -1, clip: 1}, 0)
    Z = b.var("Z")
    b.eq({Z: 20, **{r[w]: -1 for w in wells}}, -600)
    spec = p["pwl_functions"]["Z2"]
    Z2 = pwl(b, "Z2", Z, spec["nodes"], spec["values"])
    fwc = p["layer2"]["FWIT"]["coefficients"]
    b.le({Z: fwc["Z"]}, epsilon-fwc["intercept"])
    ext = p["experimental_extension"]
    regimes = {}
    threshold = ext["regime_threshold"]
    for w in ext["wells"]:
        y = b.var(f"regime_{w}", binary=True)
        regimes[w] = y
        lo, hi = p["decision_variables"]["domains"][w]
        b.le({q[w]: 1, y: -(hi-threshold)}, threshold)
        b.ge({q[w]: 1, y: -(threshold-lo)}, lo)
    b.le({regimes[w]: 1 for w in ext["wells"]}, ext["max_high_regimes"])
    b.le({q[w]: 1 for w in ext["wells"]}, ext["group_capacity"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    obj = {r[w]: -fc[f"r{i+1}"]/20 for i, w in enumerate(wells)}
    obj[Z2] = -fc["Z2"]
    result = b.solve(obj)
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "solver_error"}.get(result.status, "solver_error")
    output = {"status": status, "epsilon_FWIT": epsilon, "requested": None, "realized": None,
              "R": None, "FOPT": None, "FWIT": None, "solver_gap": None, "regimes": None}
    if result.x is not None:
        requested = {w: float(result.x[q[w]]) for w in wells}
        realized, deficits, R, fopt, fwit = evaluate(p, requested)
        model_r_error = max(abs(realized[w]-result.x[r[w]]) for w in wells)
        regime_values = {w: int(round(result.x[regimes[w]])) for w in ext["wells"]}
        regime_valid = (sum(regime_values.values()) <= ext["max_high_regimes"]
                        and sum(requested[w] for w in ext["wells"]) <= ext["group_capacity"]+1e-6
                        and all(requested[w] <= threshold+1e-6 if regime_values[w] == 0
                                else requested[w] >= threshold-1e-6 for w in ext["wells"]))
        if model_r_error > 1e-5 or fwit > epsilon+1e-4 or sum(requested.values()) > 636+1e-6 or not regime_valid:
            raise RuntimeError(f"Independent solution validation failed: r={model_r_error}, FWIT={fwit}")
        output.update(requested=requested, realized=realized, R=R, FOPT=fopt, FWIT=fwit,
                      solver_gap=float(result.mip_gap) if result.mip_gap is not None else None,
                      regimes=regime_values)
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    try:
        output = run(args.epsilon)
    except Exception as exc:
        output = {"status": "error", "epsilon_FWIT": args.epsilon, "requested": None,
                  "realized": None, "R": None, "FOPT": None, "FWIT": None,
                  "solver_gap": None, "regimes": None, "error": str(exc)}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")
    if output["status"] == "error":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
