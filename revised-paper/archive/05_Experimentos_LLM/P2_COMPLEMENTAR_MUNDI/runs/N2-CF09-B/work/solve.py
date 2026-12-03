#!/usr/bin/env python3
"""Exact mixed-integer linear model of the public P2 problem."""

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
        self.rows, self.lower, self.upper = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lo)
        self.ub.append(1 if binary else hi)
        self.integrality.append(int(binary))
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        merged = {}
        for k, a in terms:
            merged[k] = merged.get(k, 0.0) + a
        self.rows.append(merged)
        self.lower.append(lo)
        self.upper.append(hi)

    def equal(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, nodes, values):
        """Exact graph: select one closed segment and interpolate on it."""
        y = self.var(name)
        selectors, distances = [], []
        for j in range(len(nodes) - 1):
            width = nodes[j + 1] - nodes[j]
            b = self.var(f"{name}_segment_{j}", binary=True)
            t = self.var(f"{name}_distance_{j}", lo=0, hi=width)
            self.row([(t, 1), (b, -width)], hi=0)
            selectors.append(b)
            distances.append(t)
        self.equal([(b, 1) for b in selectors], 1)
        self.equal([(x, 1)] + [(b, -nodes[j]) for j, b in enumerate(selectors)]
                   + [(t, -1) for t in distances], 0)
        self.equal([(y, 1)] + [(b, -values[j]) for j, b in enumerate(selectors)]
                   + [(t, -(values[j + 1] - values[j]) /
                       (nodes[j + 1] - nodes[j])) for j, t in enumerate(distances)], 0)
        return y

    def solve(self, objective):
        ii, jj, aa = [], [], []
        for i, row in enumerate(self.rows):
            for j, a in row.items():
                if a:
                    ii.append(i)
                    jj.append(j)
                    aa.append(a)
        matrix = coo_matrix((aa, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for j, a in objective.items():
            c[j] -= a
        return milp(c, integrality=np.asarray(self.integrality),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(matrix, self.lower, self.upper),
                    options={"mip_rel_gap": 1e-9})


def interpolate(x, f):
    xs, ys = f["nodes"], f["values"]
    if x < xs[0] - 1e-6 or x > xs[-1] + 1e-6:
        raise ValueError("solution lies outside a public interpolation interval")
    if x <= xs[0]:
        return ys[0]
    for j in range(len(xs) - 1):
        if x <= xs[j + 1]:
            return ys[j] + (ys[j + 1] - ys[j]) * (x - xs[j]) / (xs[j + 1] - xs[j])
    return ys[-1]


def evaluate(p, q, r):
    wells = p["wells"]
    pwl = p["pwl_functions"]
    Q = (sum(q.values()) - 600) / 20
    for w in wells:
        f = p["layer1_deficit_models"][w]
        own = (q[w] - 80) / 20
        d = f.get("intercept", 0) + f.get("own", 0) * own + f.get("Q", 0) * Q
        if w == "INJECT3":
            d += f["own2"] * interpolate(own, pwl["own2_INJECT3"])
            d += f["Q2"] * interpolate(Q, pwl["Q2"])
        expected = q[w] - min(max(d, 0), q[w])
        if abs(expected - r[w]) > 2e-4:
            raise ValueError(f"reported realized rate violates clipping for {w}")
    R = sum(r.values())
    Z = (R - 600) / 20
    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = fc["intercept"] + sum(fc[f"r{i}"] * (r[w] - 80) / 20
                                  for i, w in enumerate(wells, 1))
    FOPT += fc["Z2"] * interpolate(Z, pwl["Z2"])
    wc = p["layer2"]["FWIT"]["coefficients"]
    FWIT = wc["intercept"] + wc["Z"] * Z
    return R, FOPT, FWIT


def build_and_solve(p, epsilon):
    m = Model()
    wells = p["wells"]
    dv = p["decision_variables"]
    q, r, own, real = {}, {}, {}, {}
    for w in wells:
        lo, hi = (dv["fixed"][w], dv["fixed"][w]) if w in dv["fixed"] else dv["domains"][w]
        q[w] = m.var(f"q_{w}", lo, hi)
        r[w] = m.var(f"r_{w}")
        own[w] = m.var(f"own_{w}")
        real[w] = m.var(f"real_{w}")
        m.equal([(own[w], 20), (q[w], -1)], -80)
        m.equal([(real[w], 20), (r[w], -1)], -80)
    m.row([(q[w], 1) for w in wells], hi=dv["capacity_requested"])
    Q = m.var("Q")
    m.equal([(Q, 20)] + [(q[w], -1) for w in wells], -600)
    R = m.var("R")
    m.equal([(R, 1)] + [(r[w], -1) for w in wells], 0)
    Z = m.var("Z")
    m.equal([(Z, 20), (R, -1)], -600)

    pf = p["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", own["INJECT3"],
                 pf["own2_INJECT3"]["nodes"], pf["own2_INJECT3"]["values"])
    Q2 = m.pwl("Q2", Q, pf["Q2"]["nodes"], pf["Q2"]["values"])
    Z2 = m.pwl("Z2", Z, pf["Z2"]["nodes"], pf["Z2"]["values"])

    for w in wells:
        f = p["layer1_deficit_models"][w]
        if not f:
            m.equal([(r[w], 1), (q[w], -1)], 0)
            continue
        d = m.var(f"deficit_{w}")
        terms = [(d, 1), (Q, -f.get("Q", 0)), (own[w], -f.get("own", 0))]
        if w == "INJECT3":
            terms += [(own2, -f["own2"]), (Q2, -f["Q2"])]
        m.equal(terms, f.get("intercept", 0))
        L, U = p["deficit_bounds"][w]
        # Public bounds certify d <= U < min(q), so clip(d,0,q)=max(d,0).
        qmin = dv["fixed"][w] if w in dv["fixed"] else dv["domains"][w][0]
        if U >= qmin:
            raise ValueError(f"public deficit bound does not certify clipping for {w}")
        loss = m.var(f"loss_{w}", lo=0, hi=max(0, U))
        active = m.var(f"positive_deficit_{w}", binary=True)
        m.equal([(r[w], 1), (q[w], -1), (loss, 1)], 0)
        m.row([(loss, 1), (d, -1)], lo=0)
        m.row([(loss, 1), (active, -U)], hi=0)
        m.row([(loss, 1), (d, -1), (active, -L)], hi=-L)

    regimes = {}
    if "experimental_extension" in p:
        e = p["experimental_extension"]
        for w in e["wells"]:
            lo, hi = dv["domains"][w]
            threshold = e["regime_threshold"]
            y = m.var(f"regime_{w}", binary=True)
            regimes[w] = y
            # y=0: q<=threshold; y=1: q>=threshold.
            m.row([(q[w], 1), (y, -(hi - threshold))], hi=threshold)
            m.row([(q[w], 1), (y, -(threshold - lo))], lo=lo)
        m.row([(regimes[w], 1) for w in e["wells"]], hi=e["max_high_regimes"])
        m.row([(q[w], 1) for w in e["wells"]], hi=e["group_capacity"])

    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    m.equal([(FOPT, 1)] + [(real[w], -fc[f"r{i}"]) for i, w in enumerate(wells, 1)]
            + [(Z2, -fc["Z2"])], fc["intercept"])
    wc = p["layer2"]["FWIT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.equal([(FWIT, 1), (Z, -wc["Z"])], wc["intercept"])
    m.row([(FWIT, 1)], hi=epsilon)
    solution = m.solve({FOPT: 1})
    if solution.status != 0 or solution.x is None:
        return {"status": "infeasible" if solution.status == 2 else "error",
                "epsilon_FWIT": epsilon, "requested": None, "realized": None,
                "R": None, "FOPT": None, "FWIT": None, "solver_gap": None,
                **({"regimes": None} if regimes else {}), "solver_message": solution.message}
    x = solution.x
    requested = {w: float(x[q[w]]) for w in wells}
    realized = {w: float(x[r[w]]) for w in wells}
    realized_sum, fopt, fwit = evaluate(p, requested, realized)
    if fwit > epsilon + 0.001:
        raise ValueError("solver point violates epsilon constraint")
    result = {"status": "optimal", "epsilon_FWIT": epsilon,
              "requested": requested, "realized": realized,
              "R": realized_sum, "FOPT": fopt, "FWIT": fwit,
              "solver_gap": float(solution.mip_gap)}
    if regimes:
        result["regimes"] = {w: int(round(x[j])) for w, j in regimes.items()}
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    result = build_and_solve(p, args.epsilon)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
