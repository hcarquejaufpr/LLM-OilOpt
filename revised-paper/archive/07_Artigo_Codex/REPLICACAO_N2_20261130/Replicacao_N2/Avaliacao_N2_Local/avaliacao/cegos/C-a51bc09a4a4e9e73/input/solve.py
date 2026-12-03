#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 problem, including experimental regimes."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "shared" / "problema_p2_public.json").read_text())


class Model:
    def __init__(self):
        self.names = []
        self.lower = []
        self.upper = []
        self.integer = []
        self.rows = []

    def var(self, name, lower=-math.inf, upper=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lower)
        self.upper.append(1.0 if binary else upper)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, terms, lower=-math.inf, upper=math.inf):
        self.rows.append((terms, lower, upper))

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, nodes, values):
        """Disaggregated one-segment interpolation: exact graph, no extrapolation."""
        y = self.var(name)
        selectors = []
        fractions = []
        for k in range(len(nodes) - 1):
            s = self.var(f"{name}_segment_{k}", binary=True)
            t = self.var(f"{name}_fraction_{k}", lower=0)
            selectors.append(s)
            fractions.append(t)
            self.row({t: 1, s: -1}, upper=0)
        self.eq({s: 1 for s in selectors}, 1)
        xrow = {x: 1}
        yrow = {y: 1}
        for k, (s, t) in enumerate(zip(selectors, fractions)):
            xrow[s] = -nodes[k]
            xrow[t] = -(nodes[k + 1] - nodes[k])
            yrow[s] = -values[k]
            yrow[t] = -(values[k + 1] - values[k])
        self.eq(xrow, 0)
        self.eq(yrow, 0)
        return y

    def solve(self, objective):
        ri, ci, vv = [], [], []
        for j, (terms, _, _) in enumerate(self.rows):
            for i, value in terms.items():
                if value:
                    ri.append(j)
                    ci.append(i)
                    vv.append(value)
        matrix = coo_matrix((vv, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1.0
        result = milp(
            c,
            integrality=np.array(self.integer),
            bounds=Bounds(self.lower, self.upper),
            constraints=LinearConstraint(
                matrix,
                [row[1] for row in self.rows],
                [row[2] for row in self.rows],
            ),
            options={"mip_rel_gap": 1e-9},
        )
        return result


def build(epsilon):
    m = Model()
    wells = DATA["wells"]
    domains = DATA["decision_variables"]["domains"]
    q = {}
    for w in wells:
        if w in DATA["decision_variables"]["fixed"]:
            v = DATA["decision_variables"]["fixed"][w]
            q[w] = m.var("q_" + w, v, v)
        else:
            lo, hi = domains[w]
            q[w] = m.var("q_" + w, lo, hi)
    m.row({q[w]: 1 for w in wells}, upper=DATA["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own_INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    p = DATA["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", own3, **{k: p["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = m.pwl("Q2", Q, **{k: p["Q2"][k] for k in ("nodes", "values")})

    r = {}
    d = {}
    for w in wells:
        r[w] = m.var("r_" + w)
        model = DATA["layer1_deficit_models"][w]
        if not model:
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d[w] = m.var("deficit_" + w)
        coefficients = {d[w]: 1}
        if "own" in model:
            coefficients[q[w]] = -model["own"] / 20
        if "Q" in model:
            coefficients[Q] = -model["Q"]
        if "own2" in model:
            coefficients[own2] = -model["own2"]
        if "Q2" in model:
            coefficients[Q2] = -model["Q2"]
        rhs = model.get("intercept", 0) - 4 * model.get("own", 0)
        m.eq(coefficients, rhs)

        # Public deficit upper bounds are below each well's minimum q.
        # Thus clip(d,0,q) = max(0,d) throughout the public feasible set.
        L, U = DATA["deficit_bounds"][w]
        qmin = DATA["decision_variables"]["fixed"].get(w, domains.get(w, [None])[0])
        if not (L < 0 < U < qmin):
            raise ValueError(f"Invalid public clipping bounds for {w}")
        c = m.var("clip_" + w)
        b = m.var("positive_deficit_" + w, binary=True)
        m.row({c: 1, d[w]: -1}, lower=0)          # c >= d
        m.row({c: 1}, lower=0)                      # c >= 0
        m.row({c: 1, d[w]: -1, b: -L}, upper=-L)   # c <= d-L(1-b)
        m.row({c: 1, b: -U}, upper=0)              # c <= U*b
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)

    Z = m.var("Z")
    m.eq({Z: 20, **{r[w]: -1 for w in wells}}, -600)
    Z2 = m.pwl("Z2", Z, **{k: p["Z2"][k] for k in ("nodes", "values")})

    fopt = m.var("FOPT")
    fcoef = DATA["layer2"]["FOPT"]["coefficients"]
    frow = {fopt: 1, Z2: -fcoef["Z2"]}
    for i, w in enumerate(wells, 1):
        frow[r[w]] = -fcoef[f"r{i}"] / 20
    m.eq(frow, fcoef["intercept"] - 4 * sum(fcoef[f"r{i}"] for i in range(1, 9)))

    fwit = m.var("FWIT")
    wcoef = DATA["layer2"]["FWIT"]["coefficients"]
    m.eq({fwit: 1, Z: -wcoef["Z"]}, wcoef["intercept"])
    m.row({fwit: 1}, upper=epsilon)

    ext = DATA["experimental_extension"]
    regimes = {}
    threshold = ext["regime_threshold"]
    for w in ext["wells"]:
        y = m.var("regime_" + w, binary=True)
        regimes[w] = y
        lo, hi = domains[w]
        m.row({q[w]: 1, y: -(hi - threshold)}, upper=threshold)
        m.row({q[w]: 1, y: -(threshold - lo)}, lower=lo)
    m.row({regimes[w]: 1 for w in ext["wells"]}, upper=ext["max_high_regimes"])
    m.row({q[w]: 1 for w in ext["wells"]}, upper=ext["group_capacity"])
    return m, q, r, regimes, fopt, fwit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("--epsilon must be finite")
    output = {"status": "ERROR", "epsilon_FWIT": args.epsilon,
              "requested": None, "realized": None, "R": None,
              "FOPT": None, "FWIT": None, "solver_gap": None, "regimes": None}
    try:
        m, q, r, regimes, fopt, fwit = build(args.epsilon)
        result = m.solve(fopt)
        output["solver_message"] = result.message
        output["status"] = {0: "OPTIMAL", 1: "LIMIT", 2: "INFEASIBLE", 3: "UNBOUNDED"}.get(result.status, "ERROR")
        if result.x is not None:
            x = result.x
            output.update({
                "requested": {w: float(x[k]) for w, k in q.items()},
                "realized": {w: float(x[k]) for w, k in r.items()},
                "R": float(sum(x[k] for k in r.values())),
                "FOPT": float(x[fopt]),
                "FWIT": float(x[fwit]),
                "solver_gap": float(result.mip_gap) if result.mip_gap is not None else None,
                "regimes": {w: int(round(x[k])) for w, k in regimes.items()},
            })
    except Exception as exc:
        output["error"] = f"{type(exc).__name__}: {exc}"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    if output["status"] not in ("OPTIMAL", "INFEASIBLE"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
