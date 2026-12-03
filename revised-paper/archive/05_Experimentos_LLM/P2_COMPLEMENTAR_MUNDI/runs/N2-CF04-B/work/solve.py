#!/usr/bin/env python3
"""Exact mixed-integer linear encoding of the public P2 model."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

ROOT = Path(__file__).resolve().parent
SPEC = ROOT / "shared" / "problema_p2_public.json"


class Builder:
    def __init__(self):
        self.variables = []
        self.index = {}
        self.rows = []
        self.objective = {}

    def var(self, name, lower=-math.inf, upper=math.inf, binary=False):
        assert name not in self.index
        self.index[name] = len(self.variables)
        self.variables.append(dict(name=name, lower=lower, upper=upper,
                                   binary=binary))
        return name

    def row(self, name, terms, lower=-math.inf, upper=math.inf):
        terms = {k: float(v) for k, v in terms.items() if v != 0}
        self.rows.append(dict(name=name, terms=terms, lower=lower, upper=upper))

    def eq(self, name, terms, rhs):
        self.row(name, terms, rhs, rhs)

    def pwl(self, name, argument, data):
        """Ordered incremental segment encoding; exact for nonconvex PWL too."""
        nodes, values = data["nodes"], data["values"]
        assert len(nodes) == len(values) and len(nodes) >= 2
        output = self.var(name)
        increments = []
        switches = {}
        for j in range(len(nodes) - 1):
            width = nodes[j + 1] - nodes[j]
            assert width > 0
            t = self.var(f"{name}_t{j}", 0, width)
            increments.append(t)
            if j:
                switches[j] = self.var(f"{name}_b{j}", 0, 1, True)
                self.row(f"{name}_activate{j}",
                         {t: 1, switches[j]: -width}, upper=0)
                previous_width = nodes[j] - nodes[j - 1]
                self.row(f"{name}_fill{j-1}",
                         {increments[j-1]: 1, switches[j]: -previous_width}, lower=0)
        self.eq(f"{name}_argument", {argument: 1, **{t: -1 for t in increments}}, nodes[0])
        terms = {output: 1}
        for j, t in enumerate(increments):
            terms[t] = -(values[j+1]-values[j])/(nodes[j+1]-nodes[j])
        self.eq(f"{name}_value", terms, values[0])
        return output

    def scipy_data(self):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for name, value in row["terms"].items():
                rr.append(i); cc.append(self.index[name]); vv.append(value)
        matrix = coo_array((np.array(vv, dtype=float),
                            (np.array(rr, dtype=np.int32), np.array(cc, dtype=np.int32))),
                           shape=(len(self.rows), len(self.variables))).tocsr()
        variables = self.variables
        lower = np.array([v["lower"] for v in variables], float)
        upper = np.array([v["upper"] for v in variables], float)
        integrality = np.array([int(v["binary"]) for v in variables], np.int32)
        cost = np.zeros(len(variables))
        for name, value in self.objective.items():
            cost[self.index[name]] = value
        constraints = LinearConstraint(matrix,
                         np.array([r["lower"] for r in self.rows], float),
                         np.array([r["upper"] for r in self.rows], float))
        return cost, integrality, Bounds(lower, upper), constraints


def build(p, epsilon):
    b = Builder()
    wells = p["wells"]
    domain = p["decision_variables"]["domains"]
    fixed = p["decision_variables"]["fixed"]
    for w in wells:
        lo, hi = domain[w] if w in domain else (fixed[w], fixed[w])
        b.var(f"q_{w}", lo, hi)
        b.var(f"r_{w}")
    b.row("requested_capacity", {f"q_{w}": 1 for w in wells},
          upper=p["decision_variables"]["capacity_requested"])
    b.var("Q")
    b.eq("Q_definition", {"Q": 20, **{f"q_{w}": -1 for w in wells}}, -600)
    b.var("own_INJECT3")
    b.eq("own3_definition", {"own_INJECT3": 20, "q_INJECT3": -1}, -80)
    pwls = p["pwl_functions"]
    own2 = b.pwl("pwl_own2_INJECT3", "own_INJECT3", pwls["own2_INJECT3"])
    q2 = b.pwl("pwl_Q2", "Q", pwls["Q2"])
    for w in wells:
        m = p["layer1_deficit_models"][w]
        if not m:
            b.eq(f"realized_{w}", {f"r_{w}": 1, f"q_{w}": -1}, 0)
            continue
        d = b.var(f"d_{w}")
        terms = {d: 1}
        own_coef = m.get("own", 0)
        if own_coef:
            terms[f"q_{w}"] = -own_coef / 20
        if m.get("Q", 0):
            terms["Q"] = -m["Q"]
        if m.get("own2", 0):
            terms[own2] = -m["own2"]
        if m.get("Q2", 0):
            terms[q2] = -m["Q2"]
        b.eq(f"deficit_{w}", terms, m.get("intercept", 0)-4*own_coef)
        c = b.var(f"clip_{w}")
        y = b.var(f"clip_positive_{w}", 0, 1, True)
        L, U = p["deficit_bounds"][w]
        # Pad the provided conservative intervals for decimal roundoff only.
        L -= 1e-8
        U += 1e-8
        q_lower = domain[w][0] if w in domain else fixed[w]
        if not (L < 0 < U < q_lower):
            raise ValueError(f"invalid clipping constants for {w}")
        b.row(f"clip_ge_zero_{w}", {c: 1}, lower=0)
        b.row(f"clip_ge_deficit_{w}", {c: 1, d: -1}, lower=0)
        b.row(f"clip_le_positive_{w}", {c: 1, y: -U}, upper=0)
        b.row(f"clip_le_deficit_{w}", {c: 1, d: -1, y: -L}, upper=-L)
        b.eq(f"realized_{w}", {f"r_{w}": 1, f"q_{w}": -1, c: 1}, 0)
    b.var("Z")
    b.eq("Z_definition", {"Z": 20, **{f"r_{w}": -1 for w in wells}}, -600)
    z2 = b.pwl("pwl_Z2", "Z", pwls["Z2"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    # The constant in FOPT does not affect its maximizers.
    b.objective = {f"r_{w}": -fc[f"r{i}"]/20
                   for i, w in enumerate(wells, 1)}
    b.objective[z2] = -fc["Z2"]
    fw = p["layer2"]["FWIT"]["coefficients"]
    b.row("epsilon_FWIT", {"Z": fw["Z"]}, upper=epsilon-fw["intercept"])
    if "experimental_extension" in p:
        e = p["experimental_extension"]
        regime = {}
        for w in e["wells"]:
            y = b.var(f"regime_{w}", 0, 1, True)
            regime[w] = y
            lo, hi = domain[w]
            threshold = e["regime_threshold"]
            b.row(f"regime_lower_{w}",
                  {f"q_{w}": 1, y: -(threshold-lo)}, lower=lo)
            b.row(f"regime_upper_{w}",
                  {f"q_{w}": 1, y: -(hi-threshold)}, upper=threshold)
        b.row("regime_cardinality", {y: 1 for y in regime.values()},
              upper=e["max_high_regimes"])
        b.row("experimental_group_capacity",
              {f"q_{w}": 1 for w in e["wells"]}, upper=e["group_capacity"])
    return b


def interpolate(x, data):
    xs, ys = data["nodes"], data["values"]
    if x < xs[0]-1e-7 or x > xs[-1]+1e-7:
        raise ValueError("PWL argument outside public nodes")
    for j in range(len(xs)-1):
        if x <= xs[j+1]+1e-12:
            return ys[j]+(ys[j+1]-ys[j])*(x-xs[j])/(xs[j+1]-xs[j])
    return ys[-1]


def evaluate(p, q, r):
    z = (sum(r.values())-600)/20
    f = p["layer2"]["FOPT"]["coefficients"]
    fopt = f["intercept"] + sum(f[f"r{i}"]*(r[w]-80)/20
                                for i, w in enumerate(p["wells"], 1))
    fopt += f["Z2"]*interpolate(z, p["pwl_functions"]["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    return fopt, fw["intercept"]+fw["Z"]*z


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(SPEC.read_text())
    b = build(p, args.epsilon)
    cost, integrality, bounds, constraints = b.scipy_data()
    result = milp(cost, integrality=integrality, bounds=bounds,
                  constraints=constraints, options={"mip_rel_gap": 1e-9})
    if result.status != 0 or result.x is None:
        raise RuntimeError(f"MILP did not prove optimality: {result.message}")
    values = dict(zip(b.index, result.x))
    q = {w: float(values[f"q_{w}"]) for w in p["wells"]}
    r = {w: float(values[f"r_{w}"]) for w in p["wells"]}
    fopt, fwit = evaluate(p, q, r)
    output = dict(status="optimal",
                  epsilon_FWIT=args.epsilon, requested=q, realized=r,
                  R=sum(r.values()), FOPT=fopt, FWIT=fwit,
                  solver_gap=float(result.mip_gap))
    if "experimental_extension" in p:
        output["regimes"] = {w: int(round(values[f"regime_{w}"]))
                             for w in p["experimental_extension"]["wells"]}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
