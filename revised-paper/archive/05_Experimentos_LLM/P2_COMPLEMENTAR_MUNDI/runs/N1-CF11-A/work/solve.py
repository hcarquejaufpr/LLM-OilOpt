#!/usr/bin/env python3
"""Exact mixed-integer linear model for the public P2 instance."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "shared/problema_p2_public.json").read_text())
WELLS = DATA["wells"]


class Model:
    def __init__(self):
        self.names = []
        self.lower = []
        self.upper = []
        self.integer = []
        self.rows = []
        self.row_lower = []
        self.row_upper = []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, terms, lo=-math.inf, hi=math.inf):
        clean = {}
        for k, coefficient in terms:
            clean[k] = clean.get(k, 0.0) + coefficient
        self.rows.append(clean)
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def le(self, terms, rhs):
        self.row(terms, hi=rhs)

    def ge(self, terms, rhs):
        self.row(terms, lo=rhs)

    def matrices(self):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                if v:
                    ii.append(i)
                    jj.append(j)
                    vv.append(v)
        a = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        return Bounds(self.lower, self.upper), LinearConstraint(a, self.row_lower, self.row_upper)


def add_pwl(m, name, argument, nodes, values):
    """Convex combination with exactly one active adjacent segment (no extrapolation)."""
    n = len(nodes)
    lam = [m.var(f"{name}.lambda.{k}", 0, 1) for k in range(n)]
    segment = [m.var(f"{name}.segment.{k}", binary=True) for k in range(n - 1)]
    output = m.var(f"{name}.value")
    m.eq([(k, 1) for k in lam], 1)
    m.eq([(k, 1) for k in segment], 1)
    m.eq([(argument, 1)] + [(k, -v) for k, v in zip(lam, nodes)], 0)
    m.eq([(output, 1)] + [(k, -v) for k, v in zip(lam, values)], 0)
    for k in range(n):
        active = []
        if k:
            active.append((segment[k - 1], -1))
        if k < n - 1:
            active.append((segment[k], -1))
        m.le([(lam[k], 1)] + active, 0)
    return output


def build(epsilon):
    m = Model()
    domains = DATA["decision_variables"]["domains"]
    cap = DATA["decision_variables"]["capacity_requested"]
    q = {}
    for well in WELLS:
        if well in DATA["decision_variables"]["fixed"]:
            v = DATA["decision_variables"]["fixed"][well]
            q[well] = m.var(f"q.{well}", v, v)
        else:
            q[well] = m.var(f"q.{well}", *domains[well])
    m.le([(q[w], 1) for w in WELLS], cap)
    Q = m.var("Q")
    m.eq([(Q, 20)] + [(q[w], -1) for w in WELLS], -600)
    own3 = m.var("own.INJECT3")
    m.eq([(own3, 20), (q["INJECT3"], -1)], -80)
    own2_data = DATA["pwl_functions"]["own2_INJECT3"]
    q2_data = DATA["pwl_functions"]["Q2"]
    own2 = add_pwl(m, "own2_INJECT3", own3, own2_data["nodes"], own2_data["values"])
    Q2 = add_pwl(m, "Q2", Q, q2_data["nodes"], q2_data["values"])

    d, r, branch = {}, {}, {}
    for well in WELLS:
        coeff = DATA["layer1_deficit_models"][well]
        d[well] = m.var(f"deficit.{well}")
        terms = [(d[well], 1)]
        rhs = coeff.get("intercept", 0)
        if "Q" in coeff:
            terms.append((Q, -coeff["Q"]))
        if "Q2" in coeff:
            terms.append((Q2, -coeff["Q2"]))
        if "own" in coeff:
            if well == "INJECT3":
                own = own3
            else:
                own = m.var(f"own.{well}")
                m.eq([(own, 20), (q[well], -1)], -80)
            terms.append((own, -coeff["own"]))
        if "own2" in coeff:
            terms.append((own2, -coeff["own2"]))
        m.eq(terms, rhs)

        r[well] = m.var(f"r.{well}")
        if not coeff:
            m.eq([(r[well], 1), (q[well], -1)], 0)
            continue
        # The supplied valid upper bound on d is smaller than the domain
        # minimum of q, so clip(d, 0, q) = max(d, 0) everywhere feasible.
        L, U = DATA["deficit_bounds"][well]
        qmin = DATA["decision_variables"]["fixed"].get(well, domains.get(well, [0])[0])
        if not U < qmin:
            raise ValueError(f"Cannot certify upper clip branch for {well}")
        # A small outward margin protects against decimal rounding in bounds.
        L = min(L, 0) - 1e-7
        U = max(U, 0) + 1e-7
        t = m.var(f"clip.{well}", 0)
        b = m.var(f"positive_deficit.{well}", binary=True)
        branch[well] = b
        m.eq([(r[well], 1), (q[well], -1), (t, 1)], 0)
        m.ge([(t, 1), (d[well], -1)], 0)
        m.le([(t, 1), (b, -U)], 0)
        m.le([(t, 1), (d[well], -1), (b, -L)], -L)

    Z = m.var("Z")
    m.eq([(Z, 20)] + [(r[w], -1) for w in WELLS], -600)
    z2_data = DATA["pwl_functions"]["Z2"]
    Z2 = add_pwl(m, "Z2", Z, z2_data["nodes"], z2_data["values"])
    opt = DATA["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    m.eq([(FOPT, 1), (Z2, -opt["Z2"])] +
         [(r[w], -opt[f"r{i}"] / 20) for i, w in enumerate(WELLS, 1)],
         opt["intercept"] - 4 * sum(opt[f"r{i}"] for i in range(1, 9)))
    fw = DATA["layer2"]["FWIT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.eq([(FWIT, 1), (Z, -fw["Z"])], fw["intercept"])
    m.le([(FWIT, 1)], epsilon)
    objective = np.zeros(len(m.names))
    objective[FOPT] = -1
    return m, objective, q, r, branch, FOPT, FWIT


def interpolate(x, nodes, values):
    if x < nodes[0] - 1e-6 or x > nodes[-1] + 1e-6:
        raise ValueError("PWL argument outside public nodes")
    x = min(max(x, nodes[0]), nodes[-1])
    for k in range(len(nodes) - 1):
        if x <= nodes[k + 1]:
            fraction = (x - nodes[k]) / (nodes[k + 1] - nodes[k])
            return values[k] + fraction * (values[k + 1] - values[k])
    return values[-1]


def verify(requested, realized, fopt, fwit, epsilon):
    Q = (sum(requested.values()) - 600) / 20
    p = DATA["pwl_functions"]
    own3 = (requested["INJECT3"] - 80) / 20
    feat = {
        "Q2": interpolate(Q, p["Q2"]["nodes"], p["Q2"]["values"]),
        "own2": interpolate(own3, p["own2_INJECT3"]["nodes"], p["own2_INJECT3"]["values"]),
    }
    independent = {}
    for w in WELLS:
        c = DATA["layer1_deficit_models"][w]
        own = (requested[w] - 80) / 20
        deficit = c.get("intercept", 0) + c.get("Q", 0) * Q + c.get("own", 0) * own + c.get("Q2", 0) * feat["Q2"] + c.get("own2", 0) * feat["own2"]
        independent[w] = requested[w] - min(max(deficit, 0), requested[w])
        if abs(realized[w] - independent[w]) > 2e-5:
            raise ValueError(f"Clipping verification failed for {w}")
    Z = (sum(independent.values()) - 600) / 20
    z2 = interpolate(Z, p["Z2"]["nodes"], p["Z2"]["values"])
    fc = DATA["layer2"]["FOPT"]["coefficients"]
    expected_fopt = fc["intercept"] + sum(fc[f"r{i}"] * (independent[w] - 80) / 20 for i, w in enumerate(WELLS, 1)) + fc["Z2"] * z2
    wc = DATA["layer2"]["FWIT"]["coefficients"]
    expected_fwit = wc["intercept"] + wc["Z"] * Z
    if abs(fopt - expected_fopt) > 1e-3 or abs(fwit - expected_fwit) > 1e-3:
        raise ValueError("Layer 2 verification failed")
    if sum(requested.values()) > 636 + 1e-5 or fwit > epsilon + 1e-4:
        raise ValueError("Public feasibility verification failed")


def solve(epsilon):
    m, c, q, r, branch, fi, wi = build(epsilon)
    bounds, linear = m.matrices()
    result = milp(c, integrality=m.integer, bounds=bounds, constraints=linear,
                  options={"mip_rel_gap": 1e-9})
    statuses = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}
    output = {"status": statuses.get(result.status, "error"), "epsilon_FWIT": epsilon,
              "requested": None, "realized": None, "R": None, "FOPT": None,
              "FWIT": None, "solver_gap": None}
    if result.x is not None:
        x = result.x
        requested = {w: float(x[q[w]]) for w in WELLS}
        realized = {w: float(x[r[w]]) for w in WELLS}
        output.update(requested=requested, realized=realized,
                      R=float(sum(realized.values())), FOPT=float(x[fi]),
                      FWIT=float(x[wi]), solver_gap=float(result.mip_gap),
                      regimes={w: int(round(float(x[branch[w]]))) if w in branch else 0 for w in WELLS})
        verify(requested, realized, output["FOPT"], output["FWIT"], epsilon)
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    try:
        result = solve(args.epsilon)
    except Exception as exc:
        result = {"status": "error", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "error": f"{type(exc).__name__}: {exc}"}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if result["status"] == "error":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
