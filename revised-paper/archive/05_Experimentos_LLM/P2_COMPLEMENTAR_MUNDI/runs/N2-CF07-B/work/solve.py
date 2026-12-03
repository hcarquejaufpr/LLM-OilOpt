#!/usr/bin/env python3
"""Exact disjunctive MILP for the public P2 specification."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.row_lb, self.row_ub, self.labels = [], [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lo)
        self.ub.append(1.0 if binary else hi)
        self.integrality.append(int(binary))
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf, label=""):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.row_lb.append(lo)
        self.row_ub.append(hi)
        self.labels.append(label)

    def eq(self, terms, rhs, label):
        self.row(terms, rhs, rhs, label)

    def pwl(self, name, argument, nodes, values):
        """One selected segment; local interpolation fraction on that segment."""
        assert len(nodes) == len(values) and all(a < b for a, b in zip(nodes, nodes[1:]))
        value = self.var(name)
        select = [self.var(f"{name}.segment.{j}", binary=True) for j in range(len(nodes)-1)]
        fraction = [self.var(f"{name}.fraction.{j}", 0, 1) for j in range(len(select))]
        self.eq({b: 1 for b in select}, 1, f"{name}:one_segment")
        for j, (b, t) in enumerate(zip(select, fraction)):
            self.row({t: 1, b: -1}, hi=0, label=f"{name}:fraction_{j}")
        xrow = {argument: 1}
        vrow = {value: 1}
        for j, (b, t) in enumerate(zip(select, fraction)):
            xrow[b] = -nodes[j]
            xrow[t] = -(nodes[j+1]-nodes[j])
            vrow[b] = -values[j]
            vrow[t] = -(values[j+1]-values[j])
        self.eq(xrow, 0, f"{name}:argument")
        self.eq(vrow, 0, f"{name}:value")
        return value

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, a in row.items():
                ii.append(i); jj.append(j); vv.append(a)
        a = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for k, coefficient in objective.items():
            c[k] = coefficient
        return milp(c, integrality=np.array(self.integrality),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(a, self.row_lb, self.row_ub),
                    options={"mip_rel_gap": 1e-9})


def interpolate(x, table):
    xs, ys = table["nodes"], table["values"]
    if x < xs[0]-1e-7 or x > xs[-1]+1e-7:
        raise ValueError("PWL argument outside public nodes")
    for j in range(len(xs)-1):
        if x <= xs[j+1]+1e-10:
            return ys[j] + (ys[j+1]-ys[j]) * (x-xs[j])/(xs[j+1]-xs[j])
    return ys[-1]


def evaluate(p, q):
    wells = p["wells"]
    q_feature = (sum(q.values())-600)/20
    deficits = {}
    for w in wells:
        model = p["layer1_deficit_models"][w]
        own = (q[w]-80)/20
        d = model.get("intercept", 0) + model.get("own", 0)*own + model.get("Q", 0)*q_feature
        if w == "INJECT3":
            d += model["own2"]*interpolate(own, p["pwl_functions"]["own2_INJECT3"])
            d += model["Q2"]*interpolate(q_feature, p["pwl_functions"]["Q2"])
        deficits[w] = d
    r = {w: q[w]-min(max(deficits[w], 0), q[w]) for w in wells}
    total = sum(r.values())
    z = (total-600)/20
    f = p["layer2"]["FOPT"]["coefficients"]
    fopt = f["intercept"] + sum(f[f"r{i}"]*(r[w]-80)/20 for i, w in enumerate(wells, 1))
    fopt += f["Z2"]*interpolate(z, p["pwl_functions"]["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    fwit = fw["intercept"] + fw["Z"]*z
    return r, total, fopt, fwit


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    fixed = p["decision_variables"]["fixed"]
    domains = p["decision_variables"]["domains"]
    q = {w: m.var(f"q.{w}", *(fixed[w], fixed[w]) if w in fixed else domains[w]) for w in wells}
    r = {w: m.var(f"r.{w}") for w in wells}
    m.row({q[w]: 1 for w in wells}, hi=p["decision_variables"]["capacity_requested"], label="requested_capacity")
    q_feature = m.var("Q")
    m.eq({q_feature: 20, **{q[w]: -1 for w in wells}}, -600, "Q_definition")
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80, "own3_definition")
    pwls = p["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", own3, pwls["own2_INJECT3"]["nodes"], pwls["own2_INJECT3"]["values"])
    q2 = m.pwl("Q2", q_feature, pwls["Q2"]["nodes"], pwls["Q2"]["values"])
    d = {}
    for w in wells:
        co = p["layer1_deficit_models"][w]
        d[w] = m.var(f"deficit.{w}")
        row = {d[w]: 1, q[w]: -co.get("own", 0)/20, q_feature: -co.get("Q", 0)}
        if w == "INJECT3":
            row[own2] = -co["own2"]
            row[q2] = -co["Q2"]
        m.eq(row, co.get("intercept", 0)-4*co.get("own", 0), f"deficit_{w}")
        if not co:
            m.eq({r[w]: 1, q[w]: -1}, 0, f"realized_{w}")
        else:
            # Public valid deficit bounds prove d < q at every feasible point.
            # Thus clip(d,0,q) = max(d,0); the upper clip is never active.
            lower, upper = p["deficit_bounds"][w]
            assert lower <= 0 <= upper and upper < (fixed[w] if w in fixed else domains[w][0])
            clipped = m.var(f"clipped.{w}", 0)
            active = m.var(f"positive.{w}", binary=True)
            m.eq({r[w]: 1, q[w]: -1, clipped: 1}, 0, f"realized_{w}")
            m.row({clipped: 1, d[w]: -1}, lo=0, label=f"clip_lower_{w}")
            m.row({clipped: 1, d[w]: -1, active: -lower}, hi=-lower, label=f"clip_upper_active_{w}")
            m.row({clipped: 1, active: -upper}, hi=0, label=f"clip_upper_inactive_{w}")
    z = m.var("Z")
    m.eq({z: 20, **{r[w]: -1 for w in wells}}, -600, "Z_definition")
    z2 = m.pwl("Z2", z, pwls["Z2"]["nodes"], pwls["Z2"]["values"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    m.row({z: fw["Z"]}, hi=epsilon-fw["intercept"], label="FWIT_epsilon")
    extension = p.get("experimental_extension")
    regimes = {}
    if extension:
        t = extension["regime_threshold"]
        for w in extension["wells"]:
            y = regimes[w] = m.var(f"regime.{w}", binary=True)
            lo, hi = domains[w]
            m.row({q[w]: 1, y: -(hi-t)}, hi=t, label=f"regime_low_{w}")
            m.row({q[w]: 1, y: -(t-lo)}, lo=lo, label=f"regime_high_{w}")
        m.row({regimes[w]: 1 for w in extension["wells"]}, hi=extension["max_high_regimes"], label="regime_cardinality")
        m.row({q[w]: 1 for w in extension["wells"]}, hi=extension["group_capacity"], label="regime_group_capacity")
    f = p["layer2"]["FOPT"]["coefficients"]
    objective = {r[w]: -f[f"r{i}"]/20 for i, w in enumerate(wells, 1)}
    objective[z2] = -f["Z2"]
    return m, q, regimes, objective


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    model, qindex, yindex, objective = build(p, args.epsilon)
    result = model.solve(objective)
    if result.status == 2:
        output = {"status": "infeasible", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None}
        if yindex:
            output["regimes"] = None
        args.output.write_text(json.dumps(output, indent=2) + "\n")
        return
    if result.x is None or result.status != 0:
        raise RuntimeError(f"MILP did not prove optimum: {result.message}")
    q = {w: float(result.x[k]) for w, k in qindex.items()}
    r, total, fopt, fwit = evaluate(p, q)
    if fwit > args.epsilon + 1e-5:
        raise RuntimeError("solver solution violates epsilon after direct evaluation")
    output = {"status": "optimal", "epsilon_FWIT": args.epsilon,
              "requested": q, "realized": r, "R": total,
              "FOPT": fopt, "FWIT": fwit, "solver_gap": float(result.mip_gap)}
    if yindex:
        output["regimes"] = {w: int(round(result.x[k])) for w, k in yindex.items()}
    args.output.write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
