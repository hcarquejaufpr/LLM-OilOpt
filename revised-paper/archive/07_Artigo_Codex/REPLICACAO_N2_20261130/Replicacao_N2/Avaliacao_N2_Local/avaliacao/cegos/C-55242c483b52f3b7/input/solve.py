#!/usr/bin/env python3
"""Exact mixed-integer linear representation of the public P2 problem."""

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
        self.rows, self.lhs, self.rhs = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append(terms)
        self.lhs.append(lo)
        self.rhs.append(hi)

    def eq(self, terms, value=0.0):
        self.row(terms, value, value)

    def pwl(self, label, argument, nodes, values):
        """One selected segment and its local interpolation coordinate."""
        assert len(nodes) == len(values) and len(nodes) >= 2
        assert all(a < b for a, b in zip(nodes, nodes[1:]))
        value = self.var(label)
        segments = [self.var(f"{label}_segment_{j}", binary=True)
                    for j in range(len(nodes) - 1)]
        local = [self.var(f"{label}_local_{j}", lo=0)
                 for j in range(len(segments))]
        self.eq({k: 1 for k in segments}, 1)
        for t, b in zip(local, segments):
            self.row({t: 1, b: -1}, hi=0)
        xrow, yrow = {argument: 1}, {value: 1}
        for j, (b, t) in enumerate(zip(segments, local)):
            xrow[b] = -nodes[j]
            xrow[t] = -(nodes[j + 1] - nodes[j])
            yrow[b] = -values[j]
            yrow[t] = -(values[j + 1] - values[j])
        self.eq(xrow)
        self.eq(yrow)
        return value

    def solve(self, objective):
        ri, ci, data = [], [], []
        for i, row in enumerate(self.rows):
            for j, coefficient in row.items():
                if coefficient:
                    ri.append(i)
                    ci.append(j)
                    data.append(coefficient)
        a = coo_matrix((data, (ri, ci)),
                       shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(a, self.lhs, self.rhs),
                    options={"mip_rel_gap": 1e-9})


def build_and_solve(p, epsilon):
    m = Model()
    wells = p["wells"]
    decision = p["decision_variables"]
    q = {}
    for w in wells:
        if w in decision["fixed"]:
            v = decision["fixed"][w]
            q[w] = m.var(f"q_{w}", v, v)
        else:
            lo, hi = decision["domains"][w]
            q[w] = m.var(f"q_{w}", lo, hi)
    m.row({i: 1 for i in q.values()}, hi=decision["capacity_requested"])

    extension = p.get("experimental_extension")
    regimes = {}
    if extension:
        threshold = extension["regime_threshold"]
        for w in extension["wells"]:
            y = m.var(f"regime_{w}", binary=True)
            regimes[w] = y
            lo, hi = decision["domains"][w]
            # q <= threshold + (hi-threshold)y
            m.row({q[w]: 1, y: -(hi - threshold)}, hi=threshold)
            # q >= lo + (threshold-lo)y
            m.row({q[w]: 1, y: -(threshold - lo)}, lo=lo)
        m.row({y: 1 for y in regimes.values()},
              hi=extension["max_high_regimes"])
        m.row({q[w]: 1 for w in extension["wells"]},
              hi=extension["group_capacity"])

    Q = m.var("Q")
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own_INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    pwl = p["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", own3, **{
        k: pwl["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = m.pwl("Q2", Q, **{k: pwl["Q2"][k] for k in ("nodes", "values")})

    r = {}
    for w in wells:
        model = p["layer1_deficit_models"][w]
        if not model:
            r[w] = m.var(f"r_{w}")
            m.eq({r[w]: 1, q[w]: -1})
            continue
        d = m.var(f"deficit_{w}")
        dr = {d: 1, Q: -model.get("Q", 0)}
        own_coefficient = model.get("own", 0) / 20
        if own_coefficient:
            dr[q[w]] = -own_coefficient
        if w == "INJECT3":
            dr[own2] = -model["own2"]
            dr[Q2] = -model["Q2"]
        m.eq(dr, model.get("intercept", 0) - 80 * own_coefficient)

        L, U = p["deficit_bounds"][w]
        # Public bounds are valid globally; U < min(q_w), hence clip(d,0,q)=max(d,0).
        assert L <= 0 <= U and U < (decision["fixed"].get(w) or decision["domains"][w][0])
        clip = m.var(f"clip_{w}")
        positive = m.var(f"positive_deficit_{w}", binary=True)
        m.row({clip: 1, d: -1}, lo=0)
        m.row({clip: 1}, lo=0)
        m.row({clip: 1, positive: -U}, hi=0)
        m.row({clip: 1, d: -1, positive: -L}, hi=-L)
        r[w] = m.var(f"r_{w}")
        m.eq({r[w]: 1, q[w]: -1, clip: 1})

    R = m.var("R")
    m.eq({R: 1, **{r[w]: -1 for w in wells}})
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, **{k: pwl["Z2"][k] for k in ("nodes", "values")})
    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    fr = {FOPT: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        fr[r[w]] = -fc[f"r{i}"] / 20
    m.eq(fr, fc["intercept"] - 4 * sum(fc[f"r{i}"] for i in range(1, len(wells) + 1)))
    wc = p["layer2"]["FWIT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.eq({FWIT: 1, Z: -wc["Z"]}, wc["intercept"])
    m.row({FWIT: 1}, hi=epsilon)

    result = m.solve(FOPT)
    if result.status != 0 or result.x is None:
        raise RuntimeError(f"MILP did not prove optimality: {result.message}")
    x = result.x
    output = {
        "status": "optimal", "epsilon_FWIT": epsilon,
        "requested": {w: float(x[q[w]]) for w in wells},
        "realized": {w: float(x[r[w]]) for w in wells},
        "R": float(x[R]), "FOPT": float(x[FOPT]), "FWIT": float(x[FWIT]),
        "solver_gap": float(result.mip_gap),
    }
    if extension:
        output["regimes"] = {w: int(round(x[y])) for w, y in regimes.items()}
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("--epsilon must be finite")
    p = json.loads(PROBLEM.read_text())
    output = build_and_solve(p, args.epsilon)
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
