#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 problem (SciPy/HiGHS)."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lo, self.hi, self.cost, self.integrality = [], [], [], [], []
        self.rows, self.row_lo, self.row_hi = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False, cost=0.0):
        j = len(self.names)
        self.names.append(name)
        self.lo.append(0.0 if binary else lo)
        self.hi.append(1.0 if binary else hi)
        self.integrality.append(int(binary))
        self.cost.append(cost)
        return j

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append(terms)
        self.row_lo.append(lo)
        self.row_hi.append(hi)

    def eq(self, terms, value=0.0):
        self.row(terms, value, value)

    def solve(self):
        rr, cc, vv = [], [], []
        for i, terms in enumerate(self.rows):
            for j, v in terms.items():
                if v:
                    rr.append(i); cc.append(j); vv.append(v)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.array(self.cost), integrality=np.array(self.integrality),
                    bounds=Bounds(self.lo, self.hi),
                    constraints=LinearConstraint(matrix, self.row_lo, self.row_hi),
                    options={"mip_rel_gap": 1e-9})


def pwl(model, name, x, spec):
    nodes, values = spec["nodes"], spec["values"]
    assert len(nodes) == len(values) and len(nodes) >= 2
    assert all(b > a for a, b in zip(nodes, nodes[1:]))
    y = model.var(name)
    segments = []
    for k in range(len(nodes)-1):
        z = model.var(f"{name}_segment_{k}", binary=True)
        t = model.var(f"{name}_fraction_{k}", lo=0, hi=1)
        model.row({t: 1, z: -1}, hi=0)
        segments.append((z, t))
    model.eq({z: 1 for z, _ in segments}, 1)
    xrow = {x: 1}
    yrow = {y: 1}
    for k, (z, t) in enumerate(segments):
        xrow[z] = -nodes[k]
        xrow[t] = -(nodes[k+1]-nodes[k])
        yrow[z] = -values[k]
        yrow[t] = -(values[k+1]-values[k])
    model.eq(xrow)
    model.eq(yrow)
    return y


def interpolate(spec, x):
    nodes, values = spec["nodes"], spec["values"]
    for k in range(len(nodes)-1):
        if nodes[k] - 1e-7 <= x <= nodes[k+1] + 1e-7:
            t = (x-nodes[k])/(nodes[k+1]-nodes[k])
            return values[k] + t*(values[k+1]-values[k])
    raise ValueError(f"PWL argument {x} outside public nodes")


def physical_values(data, requested):
    wells = data["wells"]
    Q = (sum(requested.values())-600)/20
    o3 = (requested["INJECT3"]-80)/20
    p_own = interpolate(data["pwl_functions"]["own2_INJECT3"], o3)
    p_Q = interpolate(data["pwl_functions"]["Q2"], Q)
    deficit, realized = {}, {}
    for well in wells:
        coeff = data["layer1_deficit_models"][well]
        d = (coeff.get("intercept", 0) + coeff.get("own", 0)*(requested[well]-80)/20
             + coeff.get("Q", 0)*Q + coeff.get("own2", 0)*p_own
             + coeff.get("Q2", 0)*p_Q)
        deficit[well] = d
        realized[well] = requested[well] - min(max(d, 0), requested[well])
    Z = (sum(realized.values())-600)/20
    p_Z = interpolate(data["pwl_functions"]["Z2"], Z)
    f = data["layer2"]["FOPT"]["coefficients"]
    w = data["layer2"]["FWIT"]["coefficients"]
    FOPT = f["intercept"] + sum(f[f"r{i}"]*(realized[well]-80)/20 for i, well in enumerate(wells, 1)) + f["Z2"]*p_Z
    FWIT = w["intercept"] + w["Z"]*Z
    return deficit, realized, FOPT, FWIT


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    domains = data["decision_variables"]["domains"]
    fixed = data["decision_variables"]["fixed"]
    q = {}
    for well in wells:
        lo, hi = (fixed[well], fixed[well]) if well in fixed else domains[well]
        q[well] = m.var(f"q_{well}", lo, hi)
    m.row({q[w]: 1 for w in wells}, hi=data["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 1, **{q[w]: -0.05 for w in wells}}, -30)
    own = {}
    for well in wells:
        if "own" in data["layer1_deficit_models"][well] or well == "INJECT3":
            own[well] = m.var(f"own_{well}")
            m.eq({own[well]: 1, q[well]: -0.05}, -4)
    p_own = pwl(m, "own2_INJECT3", own["INJECT3"], data["pwl_functions"]["own2_INJECT3"])
    p_Q = pwl(m, "Q2", Q, data["pwl_functions"]["Q2"])
    d, c, r = {}, {}, {}
    for well in wells:
        d[well] = m.var(f"deficit_{well}")
        c[well] = m.var(f"clipped_{well}", lo=0)
        r[well] = m.var(f"r_{well}")
        coeff = data["layer1_deficit_models"][well]
        terms = {d[well]: 1}
        for key, j in (("own", own.get(well)), ("Q", Q), ("own2", p_own), ("Q2", p_Q)):
            if key in coeff:
                terms[j] = -coeff[key]
        m.eq(terms, coeff.get("intercept", 0))
        m.eq({r[well]: 1, q[well]: -1, c[well]: 1})
        lb, ub = data["deficit_bounds"][well]
        qmin = fixed[well] if well in fixed else domains[well][0]
        if ub >= qmin:
            raise ValueError(f"Cannot eliminate upper clip branch for {well}")
        # Bounds are used for valid Big-M values, never imposed on deficit or r.
        if lb == ub == 0:
            m.eq({c[well]: 1})
        else:
            b = m.var(f"positive_deficit_{well}", binary=True)
            Mminus = max(0.0, -lb) + 1e-8
            Mplus = max(0.0, ub) + 1e-8
            m.row({c[well]: 1, d[well]: -1}, lo=0)
            m.row({c[well]: 1, d[well]: -1, b: Mminus}, hi=Mminus)
            m.row({c[well]: 1, b: -Mplus}, hi=0)
    Z = m.var("Z")
    m.eq({Z: 1, **{r[w]: -0.05 for w in wells}}, -30)
    p_Z = pwl(m, "Z2", Z, data["pwl_functions"]["Z2"])
    FOPT = m.var("FOPT", cost=-1)
    fw = data["layer2"]["FOPT"]["coefficients"]
    m.eq({FOPT: 1, p_Z: -fw["Z2"], **{r[w]: -fw[f"r{i}"]/20 for i, w in enumerate(wells, 1)}},
         fw["intercept"] - 4*sum(fw[f"r{i}"] for i in range(1, 9)))
    FWIT = m.var("FWIT")
    ww = data["layer2"]["FWIT"]["coefficients"]
    m.eq({FWIT: 1, Z: -ww["Z"]}, ww["intercept"])
    m.row({FWIT: 1}, hi=epsilon)
    regimes = {}
    extension = data.get("experimental_extension")
    if extension:
        threshold = extension["regime_threshold"]
        for well in extension["wells"]:
            lo, hi = domains[well]
            y = m.var(f"regime_{well}", binary=True)
            regimes[well] = y
            m.row({q[well]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[well]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({regimes[w]: 1 for w in extension["wells"]}, hi=extension["max_high_regimes"])
        m.row({q[w]: 1 for w in extension["wells"]}, hi=extension["group_capacity"])
    return m, q, r, FOPT, FWIT, regimes


def run(epsilon):
    data = json.loads(PUBLIC.read_text())
    m, q, r, f, w, regimes = build(data, epsilon)
    result = m.solve()
    statuses = {0: "optimal", 1: "limit_reached", 2: "infeasible", 3: "unbounded", 4: "solver_error"}
    output = {"status": statuses.get(result.status, "solver_error"), "epsilon_FWIT": epsilon,
              "requested": None, "realized": None, "R": None, "FOPT": None,
              "FWIT": None, "solver_gap": None}
    if regimes:
        output["regimes"] = None
    if result.x is not None:
        x = result.x
        requested = {well: float(x[j]) for well, j in q.items()}
        realized = {well: float(x[j]) for well, j in r.items()}
        output.update(requested=requested, realized=realized, R=sum(realized.values()),
                      FOPT=float(x[f]), FWIT=float(x[w]),
                      solver_gap=float(result.mip_gap) if result.mip_gap is not None else None)
        if regimes:
            output["regimes"] = {well: int(round(x[j])) for well, j in regimes.items()}
        if result.status == 0:
            _, check_r, check_f, check_w = physical_values(data, requested)
            errors = [max(abs(check_r[k]-realized[k]) for k in requested),
                      abs(check_f-output["FOPT"]), abs(check_w-output["FWIT"])]
            if errors[0] > 1e-5 or errors[1] > 1e-4 or errors[2] > 1e-4 or output["FWIT"] > epsilon + 1e-5:
                raise RuntimeError(f"Independent evaluation disagrees with MILP: {errors}")
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("--epsilon must be finite")
    try:
        output = run(args.epsilon)
    except Exception as exc:
        output = {"status": "error", "epsilon_FWIT": args.epsilon, "requested": None,
                  "realized": None, "R": None, "FOPT": None, "FWIT": None,
                  "solver_gap": None, "regimes": None, "error": str(exc)}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    if output["status"] in ("error", "solver_error"):
        print(output.get("error", output["status"]), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
