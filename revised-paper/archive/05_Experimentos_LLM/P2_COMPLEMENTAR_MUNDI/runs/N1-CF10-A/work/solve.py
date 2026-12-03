#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 instance."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


HERE = Path(__file__).resolve().parent
DATA = HERE / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names = []
        self.lb = []
        self.ub = []
        self.integer = []
        self.rows = []
        self.row_lb = []
        self.row_ub = []
        self.cost = []

    def var(self, name, lb=-math.inf, ub=math.inf, binary=False):
        j = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lb)
        self.ub.append(1.0 if binary else ub)
        self.integer.append(1 if binary else 0)
        self.cost.append(0.0)
        return j

    def row(self, terms, lb=-math.inf, ub=math.inf):
        self.rows.append({j: float(v) for j, v in terms.items() if v})
        self.row_lb.append(lb)
        self.row_ub.append(ub)

    def eq(self, terms, value=0.0):
        self.row(terms, value, value)

    def le(self, terms, value=0.0):
        self.row(terms, ub=value)

    def pwl(self, name, x, spec):
        nodes, values = spec["nodes"], spec["values"]
        y = self.var(name)
        segments = []
        fractions = []
        for k in range(len(nodes) - 1):
            segments.append(self.var(f"{name}.segment.{k}", binary=True))
            fractions.append(self.var(f"{name}.fraction.{k}", lb=0))
            self.le({fractions[-1]: 1, segments[-1]: -1})
        self.eq({j: 1 for j in segments}, 1)
        row_x = {x: 1}
        row_y = {y: 1}
        for k, (b, t) in enumerate(zip(segments, fractions)):
            row_x[b] = -nodes[k]
            row_x[t] = -(nodes[k + 1] - nodes[k])
            row_y[b] = -values[k]
            row_y[t] = -(values[k + 1] - values[k])
        self.eq(row_x)
        self.eq(row_y)
        return y

    def solve(self):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                rr.append(i)
                cc.append(j)
                vv.append(value)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        result = milp(
            np.asarray(self.cost),
            integrality=np.asarray(self.integer),
            bounds=Bounds(self.lb, self.ub),
            constraints=LinearConstraint(matrix, self.row_lb, self.row_ub),
            options={"mip_rel_gap": 1e-10},
        )
        return result


def make_model(data, epsilon):
    m = Model()
    wells = data["wells"]
    q, r, d, regimes = {}, {}, {}, {}
    for well in wells:
        if well in data["decision_variables"]["fixed"]:
            v = data["decision_variables"]["fixed"][well]
            q[well] = m.var(f"q.{well}", v, v)
        else:
            lo, hi = data["decision_variables"]["domains"][well]
            q[well] = m.var(f"q.{well}", lo, hi)
        r[well] = m.var(f"r.{well}")
        d[well] = m.var(f"deficit.{well}")
    m.le({j: 1 for j in q.values()}, data["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    m.eq({Q: 20, **{j: -1 for j in q.values()}}, -600)
    own = m.var("own.INJECT3")
    m.eq({own: 20, q["INJECT3"]: -1}, -80)
    own2 = m.pwl("own2.INJECT3", own, data["pwl_functions"]["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, data["pwl_functions"]["Q2"])

    for well in wells:
        coeff = data["layer1_deficit_models"][well]
        terms = {d[well]: 1}
        rhs = coeff.get("intercept", 0.0)
        if "own" in coeff:
            terms[q[well]] = terms.get(q[well], 0) - coeff["own"] / 20
            rhs -= coeff["own"] * 80 / 20
        if "Q" in coeff:
            terms[Q] = -coeff["Q"]
        if "own2" in coeff:
            terms[own2] = -coeff["own2"]
        if "Q2" in coeff:
            terms[Q2] = -coeff["Q2"]
        m.eq(terms, rhs)

        if coeff:
            # All public upper deficit bounds are strictly below min(q), so
            # clip(d, 0, q) = max(d, 0) throughout the public feasible set.
            lower, upper = data["deficit_bounds"][well]
            qmin = (data["decision_variables"]["fixed"].get(well)
                    or data["decision_variables"]["domains"][well][0])
            if not upper < qmin:
                raise ValueError(f"Upper clipping branch may be active: {well}")
            # The public decimals are rounded; a tiny outward margin keeps
            # their role as valid M constants without bounding deficit itself.
            lower -= 1e-8
            upper += 1e-8
            positive = m.var(f"regime.{well}", binary=True)
            regimes[well] = positive
            s = m.var(f"clipped.{well}", lb=0)
            m.eq({r[well]: 1, q[well]: -1, s: 1})
            m.row({s: 1, d[well]: -1}, lb=0)
            m.le({s: 1, d[well]: -1, positive: -lower}, -lower)
            m.le({s: 1, positive: -upper})
        else:
            m.eq({d[well]: 1})
            m.eq({r[well]: 1, q[well]: -1})
            regimes[well] = None

    Z = m.var("Z")
    m.eq({Z: 20, **{j: -1 for j in r.values()}}, -600)
    Z2 = m.pwl("Z2", Z, data["pwl_functions"]["Z2"])
    fopt = m.var("FOPT")
    oil = data["layer2"]["FOPT"]["coefficients"]
    fopt_row = {fopt: 1, Z2: -oil["Z2"]}
    fopt_rhs = oil["intercept"]
    for i, well in enumerate(wells, start=1):
        beta = oil[f"r{i}"]
        fopt_row[r[well]] = -beta / 20
        fopt_rhs -= 4 * beta
    m.eq(fopt_row, fopt_rhs)
    fwit = m.var("FWIT")
    water = data["layer2"]["FWIT"]["coefficients"]
    m.eq({fwit: 1, Z: -water["Z"]}, water["intercept"])
    m.le({fwit: 1}, epsilon)
    m.cost[fopt] = -1
    return m, {"q": q, "r": r, "d": d, "Q": Q, "Z": Z,
               "FOPT": fopt, "FWIT": fwit, "regimes": regimes}


def outcome(epsilon):
    data = json.loads(DATA.read_text())
    model, ix = make_model(data, epsilon)
    result = model.solve()
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(result.status, "error")
    answer = {"status": status, "epsilon_FWIT": epsilon,
              "requested": None, "realized": None, "R": None,
              "FOPT": None, "FWIT": None, "solver_gap": None}
    if result.x is not None:
        x = result.x
        answer.update(requested={w: float(x[j]) for w, j in ix["q"].items()},
                      realized={w: float(x[j]) for w, j in ix["r"].items()},
                      R=float(sum(x[j] for j in ix["r"].values())),
                      FOPT=float(x[ix["FOPT"]]), FWIT=float(x[ix["FWIT"]]),
                      solver_gap=float(result.mip_gap) if result.mip_gap is not None else None,
                      regimes={w: (int(round(x[j])) if j is not None else 0)
                               for w, j in ix["regimes"].items()})
    if status == "error":
        answer["error"] = result.message
    return answer


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        if not math.isfinite(args.epsilon):
            raise ValueError("--epsilon must be finite")
        answer = outcome(args.epsilon)
    except Exception as exc:
        answer = {"status": "error", "epsilon_FWIT": args.epsilon if math.isfinite(args.epsilon) else None,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "error": f"{type(exc).__name__}: {exc}"}
    args.output.write_text(json.dumps(answer, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
