#!/usr/bin/env python3
"""Solve the public P2 v3 mathematical problem as a mixed-integer linear program."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "shared" / "problema_p2_public.json").read_text())
WELLS = DATA["wells"]


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer = [], [], [], []
        self.rows, self.lo, self.hi = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        j = len(self.names)
        self.names.append(name)
        self.lb.append(lo)
        self.ub.append(hi)
        self.integer.append(int(binary))
        return j

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append(terms)
        self.lo.append(lo)
        self.hi.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, key, argument):
        spec = DATA["pwl_functions"][key]
        xs, ys = spec["nodes"], spec["values"]
        segments = []
        for k in range(len(xs) - 1):
            b = self.var(f"{key}_segment_{k}", 0, 1, True)
            t = self.var(f"{key}_fraction_{k}", 0, 1)
            self.row({t: 1, b: -1}, hi=0)
            segments.append((b, t))
        self.eq({b: 1 for b, _ in segments}, 1)
        xrow = {argument: 1}
        for k, (b, t) in enumerate(segments):
            xrow[b] = -xs[k]
            xrow[t] = -(xs[k + 1] - xs[k])
        self.eq(xrow, 0)
        value = self.var(f"{key}_value")
        vrow = {value: 1}
        for k, (b, t) in enumerate(segments):
            vrow[b] = -ys[k]
            vrow[t] = -(ys[k + 1] - ys[k])
        self.eq(vrow, 0)
        return value

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                if value:
                    ii.append(i)
                    jj.append(j)
                    vv.append(value)
        matrix = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for j, coefficient in objective.items():
            c[j] = -coefficient
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(matrix, self.lo, self.hi),
                    options={"mip_rel_gap": 1e-9})


def build(epsilon):
    m = Model()
    domains = DATA["decision_variables"]["domains"]
    q = {w: m.var(f"q_{w}", *([79.5, 79.5] if w == "INJECT1" else domains[w])) for w in WELLS}
    m.row({j: 1 for j in q.values()}, hi=DATA["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{j: -1 for j in q.values()}}, -600)
    own = m.var("own_INJECT3")
    m.eq({own: 20, q["INJECT3"]: -1}, -80)
    own2 = m.pwl("own2_INJECT3", own)
    Q2 = m.pwl("Q2", Q)

    r, clip = {}, {}
    for w in WELLS:
        r[w] = m.var(f"r_{w}")
        coefficients = DATA["layer1_deficit_models"][w]
        if not coefficients:
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d = m.var(f"deficit_{w}")
        terms = {d: 1}
        rhs = coefficients.get("intercept", 0)
        for feature, j in (("Q", Q), ("own", own), ("own2", own2), ("Q2", Q2)):
            if feature in coefficients:
                terms[j] = -coefficients[feature]
        if "own" in coefficients and w != "INJECT3":
            # own_i=(q_i-80)/20, inserted directly to avoid extra variables.
            terms[q[w]] = -coefficients["own"] / 20
            rhs -= coefficients["own"] * 4
            terms.pop(own, None)
        m.eq(terms, rhs)
        L, U = DATA["deficit_bounds"][w]
        qmin = 79.5 if w == "INJECT1" else domains[w][0]
        if not (L < 0 < U < qmin):
            raise ValueError(f"Public bounds cannot certify clipping for {w}")
        c = m.var(f"clip_{w}")
        b = m.var(f"deficit_positive_{w}", 0, 1, True)
        m.row({c: 1, d: -1}, lo=0)       # c >= d
        m.row({c: 1}, lo=0)              # c >= 0
        m.row({c: 1, b: -U}, hi=0)       # c <= U b
        m.row({c: 1, d: -1, b: -L}, hi=-L)  # c <= d-L(1-b)
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)
        clip[w] = c

    Z = m.var("Z")
    m.eq({Z: 20, **{j: -1 for j in r.values()}}, -600)
    Z2 = m.pwl("Z2", Z)
    fw = DATA["layer2"]["FWIT"]["coefficients"]
    m.row({Z: fw["Z"]}, hi=epsilon - fw["intercept"])

    ext = DATA["experimental_extension"]
    regimes = {}
    for w in ext["wells"]:
        y = m.var(f"regime_{w}", 0, 1, True)
        low, high = domains[w]
        T = ext["regime_threshold"]
        m.row({q[w]: 1, y: -(high - T)}, hi=T)
        m.row({q[w]: 1, y: -(T - low)}, lo=low)
        regimes[w] = y
    m.row({regimes[w]: 1 for w in ext["wells"]}, hi=ext["max_high_regimes"])
    m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])

    fo = DATA["layer2"]["FOPT"]["coefficients"]
    objective = {r[w]: fo[f"r{i}"] / 20 for i, w in enumerate(WELLS, 1)}
    objective[Z2] = fo["Z2"]
    return m, objective, q, r, regimes, Z, Z2


def evaluate(q, r):
    coefficients = DATA["layer2"]["FOPT"]["coefficients"]
    z = (sum(r.values()) - 600) / 20
    spec = DATA["pwl_functions"]["Z2"]
    z2 = float(np.interp(z, spec["nodes"], spec["values"]))
    fopt = coefficients["intercept"] + sum(coefficients[f"r{i}"] * (r[w] - 80) / 20 for i, w in enumerate(WELLS, 1)) + coefficients["Z2"] * z2
    fw = DATA["layer2"]["FWIT"]["coefficients"]
    return fopt, fw["intercept"] + fw["Z"] * z


def run(epsilon):
    m, objective, qidx, ridx, yidx, Z, Z2 = build(epsilon)
    result = m.solve(objective)
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "solver_error"}.get(result.status, "solver_error")
    output = {"status": status, "epsilon_FWIT": epsilon, "requested": None,
              "realized": None, "R": None, "FOPT": None, "FWIT": None,
              "solver_gap": None, "regimes": None}
    if result.x is not None:
        x = result.x
        q = {w: float(x[j]) for w, j in qidx.items()}
        r = {w: float(x[j]) for w, j in ridx.items()}
        fopt, fwit = evaluate(q, r)
        output.update(requested=q, realized=r, R=sum(r.values()),
                      FOPT=fopt, FWIT=fwit,
                      solver_gap=float(result.mip_gap) if result.mip_gap is not None else None,
                      regimes={w: int(round(x[j])) for w, j in yidx.items()})
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        if not math.isfinite(args.epsilon):
            raise ValueError("epsilon must be finite")
        output = run(args.epsilon)
    except Exception as exc:
        output = {"status": "error", "epsilon_FWIT": args.epsilon if math.isfinite(args.epsilon) else None,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "regimes": None, "error": str(exc)}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    if output["status"] not in ("optimal", "infeasible"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
