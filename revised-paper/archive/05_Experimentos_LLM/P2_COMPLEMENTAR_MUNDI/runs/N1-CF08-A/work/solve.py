#!/usr/bin/env python3
"""Exact mixed-integer linear optimization of the public P2 instance."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names = []
        self.lb = []
        self.ub = []
        self.integer = []
        self.rows = []
        self.objective = {}

    def var(self, name, lb=-math.inf, ub=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else float(lb))
        self.ub.append(1.0 if binary else float(ub))
        self.integer.append(1 if binary else 0)
        return k

    def row(self, name, coefficients, lb=-math.inf, ub=math.inf):
        terms = {int(k): float(v) for k, v in coefficients.items() if v != 0}
        self.rows.append((name, terms, float(lb), float(ub)))

    def eq(self, name, terms, rhs):
        self.row(name, terms, rhs, rhs)

    def le(self, name, terms, rhs):
        self.row(name, terms, ub=rhs)

    def ge(self, name, terms, rhs):
        self.row(name, terms, lb=rhs)

    def pwl(self, key, argument, nodes, values):
        if len(nodes) != len(values) or len(nodes) < 2:
            raise ValueError(f"Invalid PWL data for {key}")
        if any(nodes[j] >= nodes[j + 1] for j in range(len(nodes) - 1)):
            raise ValueError(f"Nonincreasing PWL nodes for {key}")
        y = self.var(f"pwl.{key}")
        lam = [self.var(f"lambda.{key}.{j}", lb=0) for j in range(len(nodes))]
        seg = [self.var(f"segment.{key}.{j}", binary=True) for j in range(len(nodes) - 1)]
        self.eq(f"pwl.{key}.convexity", {v: 1 for v in lam}, 1)
        self.eq(f"pwl.{key}.segment", {v: 1 for v in seg}, 1)
        self.eq(f"pwl.{key}.argument", {argument: 1, **{lam[j]: -nodes[j] for j in range(len(nodes))}}, 0)
        self.eq(f"pwl.{key}.value", {y: 1, **{lam[j]: -values[j] for j in range(len(nodes))}}, 0)
        for j, v in enumerate(lam):
            row = {v: 1}
            if j > 0:
                row[seg[j - 1]] = -1
            if j < len(seg):
                row[seg[j]] = -1
            self.le(f"pwl.{key}.adjacency.{j}", row, 0)
        return y

    def scipy_data(self):
        ii, jj, vv = [], [], []
        lo, hi = [], []
        for i, (_, terms, a, b) in enumerate(self.rows):
            lo.append(a)
            hi.append(b)
            for j, val in terms.items():
                ii.append(i)
                jj.append(j)
                vv.append(val)
        A = coo_array((np.array(vv, dtype=float),
                       (np.array(ii, dtype=np.int32), np.array(jj, dtype=np.int32))),
                      shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for j, value in self.objective.items():
            c[j] = value
        return c, Bounds(self.lb, self.ub), LinearConstraint(A, lo, hi), np.array(self.integer, dtype=np.int32)

    def export(self, epsilon):
        def number(x):
            return None if not math.isfinite(x) else x
        return {
            "schema": "p2-exact-milp-v1",
            "source": "shared/problema_p2_public.json",
            "epsilon_FWIT": epsilon,
            "objective": {"sense": "minimize", "coefficients": {self.names[j]: v for j, v in self.objective.items()},
                          "meaning": "minimize -FOPT, equivalent to maximize FOPT"},
            "variables": [{"name": n, "lower": number(self.lb[i]), "upper": number(self.ub[i]),
                           "type": "binary" if self.integer[i] else "continuous"}
                          for i, n in enumerate(self.names)],
            "constraints": [{"name": n, "lower": number(a), "upper": number(b),
                             "coefficients": {self.names[j]: v for j, v in terms.items()}}
                            for n, terms, a, b in self.rows],
        }


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    q = {}
    r = {}
    regime = {}
    for w in wells:
        if w in data["decision_variables"]["fixed"]:
            v = data["decision_variables"]["fixed"][w]
            q[w] = m.var(f"q.{w}", v, v)
        else:
            a, b = data["decision_variables"]["domains"][w]
            q[w] = m.var(f"q.{w}", a, b)
        r[w] = m.var(f"r.{w}")

    m.le("capacity_requested", {q[w]: 1 for w in wells}, data["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq("Q.definition", {Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq("own.INJECT3.definition", {own3: 20, q["INJECT3"]: -1}, -80)
    # The PWL input includes an explanatory argument key, which is not a model parameter.
    p = data["pwl_functions"]["own2_INJECT3"]
    own2 = m.pwl("own2_INJECT3", own3, p["nodes"], p["values"])
    p = data["pwl_functions"]["Q2"]
    Q2 = m.pwl("Q2", Q, p["nodes"], p["values"])

    for w in wells:
        coef = data["layer1_deficit_models"][w]
        if not coef:
            m.eq(f"r.{w}.zero_deficit", {r[w]: 1, q[w]: -1}, 0)
            regime[w] = None
            continue
        d = m.var(f"deficit.{w}")
        terms = {d: 1, Q: -coef.get("Q", 0), q[w]: -coef.get("own", 0) / 20}
        rhs = coef.get("intercept", 0) - 4 * coef.get("own", 0)
        if w == "INJECT3":
            terms[own2] = -coef.get("own2", 0)
            terms[Q2] = -coef.get("Q2", 0)
        m.eq(f"deficit.{w}.definition", terms, rhs)
        lower, upper = data["deficit_bounds"][w]
        q_lower = data["decision_variables"]["fixed"].get(w)
        if q_lower is None:
            q_lower = data["decision_variables"]["domains"][w][0]
        if lower > 0 or upper < 0 or upper >= q_lower:
            raise ValueError(f"Public bounds do not justify clipping formulation for {w}")
        t = m.var(f"clip.{w}", lb=0)
        b = m.var(f"regime.{w}", binary=True)
        regime[w] = b
        # t = max(d, 0). Since d <= upper < min(q), clip(d,0,q) = t.
        m.ge(f"clip.{w}.lower_deficit", {t: 1, d: -1}, 0)
        m.le(f"clip.{w}.upper_positive", {t: 1, d: -1, b: -lower}, -lower)
        m.le(f"clip.{w}.upper_zero", {t: 1, b: -upper}, 0)
        m.eq(f"r.{w}.definition", {r[w]: 1, q[w]: -1, t: 1}, 0)

    Z = m.var("Z")
    m.eq("Z.definition", {Z: 20, **{r[w]: -1 for w in wells}}, -600)
    p = data["pwl_functions"]["Z2"]
    Z2 = m.pwl("Z2", Z, p["nodes"], p["values"])
    fcoef = data["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    terms = {FOPT: 1, Z2: -fcoef["Z2"]}
    for i, w in enumerate(wells, 1):
        terms[r[w]] = -fcoef[f"r{i}"] / 20
    m.eq("FOPT.definition", terms, fcoef["intercept"] - 4 * sum(fcoef[f"r{i}"] for i in range(1, 9)))
    wcoef = data["layer2"]["FWIT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.eq("FWIT.definition", {FWIT: 1, Z: -wcoef["Z"]}, wcoef["intercept"])
    m.le("epsilon_FWIT", {FWIT: 1}, epsilon)
    m.objective = {FOPT: -1}
    return m, q, r, regime, FOPT, FWIT


def solve(epsilon, model_path=None):
    data = json.loads(DATA.read_text())
    m, q, r, regime, fopt, fwit = build(data, epsilon)
    if model_path is not None:
        Path(model_path).write_text(json.dumps(m.export(epsilon), indent=2, allow_nan=False) + "\n")
    c, bounds, constraints, integrality = m.scipy_data()
    result = milp(c, integrality=integrality, bounds=bounds, constraints=constraints,
                  options={"mip_rel_gap": 1e-9})
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(result.status, "error")
    out = {"status": status, "epsilon_FWIT": epsilon, "requested": None, "realized": None,
           "R": None, "FOPT": None, "FWIT": None, "solver_gap": None, "regimes": None}
    if result.x is not None:
        x = result.x
        out.update(requested={w: float(x[j]) for w, j in q.items()},
                   realized={w: float(x[j]) for w, j in r.items()},
                   R=float(sum(x[j] for j in r.values())), FOPT=float(x[fopt]),
                   FWIT=float(x[fwit]), solver_gap=float(result.mip_gap),
                   regimes={w: int(round(x[j])) if j is not None else 0 for w, j in regime.items()})
    if status == "error":
        out["message"] = result.message
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True)
    parser.add_argument("--model", help="optionally export the generated MILP as JSON")
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("--epsilon must be finite")
    try:
        out = solve(args.epsilon, args.model)
    except Exception as exc:
        out = {"status": "error", "epsilon_FWIT": args.epsilon, "requested": None,
               "realized": None, "R": None, "FOPT": None, "FWIT": None,
               "solver_gap": None, "regimes": None, "message": str(exc)}
    Path(args.output).write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(json.dumps(out, allow_nan=False))


if __name__ == "__main__":
    main()
