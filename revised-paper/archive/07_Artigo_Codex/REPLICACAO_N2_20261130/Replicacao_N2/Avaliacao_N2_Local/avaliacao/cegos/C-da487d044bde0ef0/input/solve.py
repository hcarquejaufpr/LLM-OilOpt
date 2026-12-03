#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 mathematical problem."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

ROOT = Path(__file__).resolve().parent
PROBLEM = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lo)
        self.ub.append(1 if binary else hi)
        self.integrality.append(int(binary))
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append(terms)
        self.row_lb.append(lo)
        self.row_ub.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, argument, spec):
        """One active segment; theta is its interpolation fraction."""
        xs, ys = spec["nodes"], spec["values"]
        assert len(xs) == len(ys) and all(a < b for a, b in zip(xs, xs[1:]))
        value = self.var(name)
        seg, theta = [], []
        for j in range(len(xs) - 1):
            z = self.var(f"{name}.segment[{j}]", binary=True)
            h = self.var(f"{name}.fraction[{j}]", lo=0, hi=1)
            seg.append(z)
            theta.append(h)
            self.row({h: 1, z: -1}, hi=0)
        self.eq({z: 1 for z in seg}, 1)
        self.eq({argument: 1, **{seg[j]: -xs[j] for j in range(len(seg))},
                 **{theta[j]: -(xs[j + 1] - xs[j]) for j in range(len(seg))}}, 0)
        self.eq({value: 1, **{seg[j]: -ys[j] for j in range(len(seg))},
                 **{theta[j]: -(ys[j + 1] - ys[j]) for j in range(len(seg))}}, 0)
        return value

    def solve(self, objective):
        matrix = lil_matrix((len(self.rows), len(self.names)))
        for k, terms in enumerate(self.rows):
            for col, coefficient in terms.items():
                matrix[k, col] = coefficient
        c = np.zeros(len(self.names))
        c[objective] = -1
        result = milp(c, integrality=np.array(self.integrality),
                      bounds=Bounds(self.lb, self.ub),
                      constraints=LinearConstraint(matrix.tocsr(), self.row_lb, self.row_ub),
                      options={"mip_rel_gap": 1e-9})
        return result


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    domains = p["decision_variables"]["domains"]
    fixed = p["decision_variables"]["fixed"]
    q = {w: m.var(f"q.{w}", *(domains[w] if w in domains else (fixed[w], fixed[w])))
         for w in wells}
    m.row({v: 1 for v in q.values()}, hi=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own2 = m.var("PWL.own2_INJECT3")
    ownarg = m.var("own.INJECT3")
    m.eq({ownarg: 20, q["INJECT3"]: -1}, -80)
    # The dedicated output variable above is replaced by the graph variable below.
    own2graph = m.pwl("graph.own2_INJECT3", ownarg, p["pwl_functions"]["own2_INJECT3"])
    m.eq({own2: 1, own2graph: -1}, 0)
    Q2 = m.pwl("graph.Q2", Q, p["pwl_functions"]["Q2"])
    r, deficits = {}, {}
    for w in wells:
        model = p["layer1_deficit_models"][w]
        d = m.var(f"deficit.{w}")
        deficits[w] = d
        terms = {d: 1}
        terms[q[w]] = -model.get("own", 0) / 20
        terms[Q] = -model.get("Q", 0)
        rhs = model.get("intercept", 0) - 4 * model.get("own", 0)
        if w == "INJECT3":
            terms[own2] = -model["own2"]
            terms[Q2] = -model["Q2"]
        m.eq(terms, rhs)
        t = m.var(f"clipped_deficit.{w}", lo=0)
        if not model:
            m.eq({t: 1}, 0)
        else:
            # Bounds are used only as valid Big-M constants, never on d or r.
            L, U = p["deficit_bounds"][w]
            margin = 1e-8
            L -= margin
            U += margin
            b = m.var(f"positive_deficit.{w}", binary=True)
            m.row({t: 1, d: -1}, lo=0)
            m.row({t: 1, b: -U}, hi=0)
            m.row({t: 1, d: -1, b: -L}, hi=-L)
        r[w] = m.var(f"r.{w}")
        m.eq({r[w]: 1, q[w]: -1, t: 1}, 0)
    R = m.var("R")
    m.eq({R: 1, **{v: -1 for v in r.values()}}, 0)
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl("graph.Z2", Z, p["pwl_functions"]["Z2"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    m.eq({FOPT: 1, Z2: -fc["Z2"],
          **{r[w]: -fc[f"r{i}"] / 20 for i, w in enumerate(wells, 1)}},
         fc["intercept"] - 4 * sum(fc[f"r{i}"] for i in range(1, 9)))
    fw = p["layer2"]["FWIT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.eq({FWIT: 1, Z: -fw["Z"]}, fw["intercept"])
    m.row({FWIT: 1}, hi=epsilon)
    regimes = {}
    if "experimental_extension" in p:
        ext = p["experimental_extension"]
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            lo, hi = domains[w]
            y = m.var(f"regime.{w}", binary=True)
            regimes[w] = y
            m.row({q[w]: 1, y: -(hi - threshold)}, hi=threshold)
            m.row({q[w]: -1, y: threshold - lo}, hi=-lo)
        m.row({v: 1 for v in regimes.values()}, hi=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    return m, q, r, R, FOPT, FWIT, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("--epsilon must be finite")
    p = json.loads(PROBLEM.read_text())
    m, q, r, R, FOPT, FWIT, regimes = build(p, args.epsilon)
    solution = m.solve(FOPT)
    if solution.x is None:
        data = {"status": "infeasible" if solution.status == 2 else "solver_error",
                "epsilon_FWIT": args.epsilon, "requested": {}, "realized": {},
                "R": None, "FOPT": None, "FWIT": None, "solver_gap": None}
        if regimes:
            data["regimes"] = {}
    else:
        x = solution.x
        data = {"status": "optimal" if solution.status == 0 else "feasible_limit",
                "epsilon_FWIT": args.epsilon,
                "requested": {w: float(x[i]) for w, i in q.items()},
                "realized": {w: float(x[i]) for w, i in r.items()},
                "R": float(x[R]), "FOPT": float(x[FOPT]), "FWIT": float(x[FWIT]),
                "solver_gap": float(solution.mip_gap)}
        if regimes:
            data["regimes"] = {w: int(round(x[i])) for w, i in regimes.items()}
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    if solution.status != 0:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
