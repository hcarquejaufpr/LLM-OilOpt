#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 problem."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


HERE = Path(__file__).resolve().parent
PUBLIC = HERE / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer = [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lb=-math.inf, ub=math.inf, integer=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(lb)
        self.ub.append(ub)
        self.integer.append(int(integer))
        return i

    def row(self, terms, lb=-math.inf, ub=math.inf):
        self.rows.append(terms)
        self.row_lb.append(lb)
        self.row_ub.append(ub)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def le(self, terms, rhs):
        self.row(terms, ub=rhs)

    def matrix(self):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                if value:
                    ii.append(i)
                    jj.append(j)
                    vv.append(value)
        return coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()


def pwl(model, name, argument, data):
    """Exact continuous PWL graph using convex weights and adjacent segment binaries."""
    nodes, values = data["nodes"], data["values"]
    assert len(nodes) == len(values) and len(nodes) >= 2
    assert all(b > a for a, b in zip(nodes, nodes[1:]))
    lam = [model.var(f"{name}.lambda.{k}", 0, 1) for k in range(len(nodes))]
    seg = [model.var(f"{name}.segment.{k}", 0, 1, True) for k in range(len(nodes) - 1)]
    value = model.var(f"{name}.value")
    model.eq({j: 1 for j in lam}, 1)
    model.eq({j: 1 for j in seg}, 1)
    for k, j in enumerate(lam):
        row = {j: 1}
        if k > 0:
            row[seg[k - 1]] = -1
        if k < len(seg):
            row[seg[k]] = -1
        model.le(row, 0)
    model.eq({argument: 1, **{j: -x for j, x in zip(lam, nodes)}}, 0)
    model.eq({value: 1, **{j: -v for j, v in zip(lam, values)}}, 0)
    return value


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    domains = data["decision_variables"]["domains"]
    q = {}
    for w in wells:
        if w in data["decision_variables"]["fixed"]:
            fixed = data["decision_variables"]["fixed"][w]
            q[w] = m.var("q." + w, fixed, fixed)
        else:
            q[w] = m.var("q." + w, *domains[w])
    m.le({q[w]: 1 for w in wells}, data["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    own3_pwl = pwl(m, "own2_INJECT3", own3, data["pwl_functions"]["own2_INJECT3"])
    Q_pwl = pwl(m, "Q2", Q, data["pwl_functions"]["Q2"])

    r, deficit, clipped, clip_binary = {}, {}, {}, {}
    for w in wells:
        terms = data["layer1_deficit_models"][w]
        d = m.var("deficit." + w)
        deficit[w] = d
        rhs = terms.get("intercept", 0)
        equation = {d: 1}
        for key, var in (("Q", Q), ("own", own3), ("own2", own3_pwl), ("Q2", Q_pwl)):
            if key in terms:
                equation[var] = equation.get(var, 0) - terms[key]
        m.eq(equation, rhs)
        c = m.var("clipped." + w, 0)
        clipped[w] = c
        low, high = data["deficit_bounds"][w]
        if low == high == 0:
            m.eq({c: 1}, 0)
        else:
            # Public interval bounds only determine M. They are not feasibility rows.
            b = m.var("clip_binary." + w, 0, 1, True)
            clip_binary[w] = b
            m.le({d: 1, c: -1}, 0)
            m.le({c: 1, d: -1, b: max(0, -low) + 1e-8}, max(0, -low) + 1e-8)
            m.le({c: 1, b: -(max(0, high) + 1e-8)}, 0)
        r[w] = m.var("r." + w)
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)

    Z = m.var("Z")
    m.eq({Z: 20, **{r[w]: -1 for w in wells}}, -600)
    Z_pwl = pwl(m, "Z2", Z, data["pwl_functions"]["Z2"])
    fwit = data["layer2"]["FWIT"]["coefficients"]
    m.le({Z: fwit["Z"]}, epsilon - fwit["intercept"])

    regimes = {}
    extension = data["experimental_extension"]
    threshold = extension["regime_threshold"]
    for w in extension["wells"]:
        y = m.var("regime." + w, 0, 1, True)
        regimes[w] = y
        low, high = domains[w]
        m.le({q[w]: 1, y: -(high - threshold)}, threshold)
        m.le({q[w]: -1, y: threshold - low}, -low)
    m.le({regimes[w]: 1 for w in regimes}, extension["max_high_regimes"])
    m.le({q[w]: 1 for w in regimes}, extension["group_capacity"])

    fopt = data["layer2"]["FOPT"]["coefficients"]
    objective = np.zeros(len(m.names))
    for i, w in enumerate(wells, start=1):
        objective[r[w]] = -fopt[f"r{i}"] / 20000  # maximize; feature (r-80)/20; scale by 1000
    objective[Z_pwl] = -fopt["Z2"] / 1000
    return m, objective, q, r, deficit, clipped, regimes, Z_pwl


def evaluate_pwl(x, spec):
    nodes, values = spec["nodes"], spec["values"]
    for k in range(len(nodes) - 1):
        if nodes[k] - 1e-7 <= x <= nodes[k + 1] + 1e-7:
            t = (x - nodes[k]) / (nodes[k + 1] - nodes[k])
            return values[k] + t * (values[k + 1] - values[k])
    raise ValueError("PWL argument outside public nodes")


def solve(epsilon, data):
    m, objective, q, r, deficit, clipped, regimes, z2_var = build(data, epsilon)
    result = milp(objective, integrality=np.array(m.integer),
                  bounds=Bounds(m.lb, m.ub),
                  constraints=LinearConstraint(m.matrix(), m.row_lb, m.row_ub),
                  options={"mip_rel_gap": 1e-9})
    status_names = {0: "optimal", 1: "limit_reached", 2: "infeasible", 3: "unbounded", 4: "solver_error"}
    output = {"status": status_names.get(result.status, "solver_error"),
              "epsilon_FWIT": epsilon, "requested": None, "realized": None,
              "R": None, "FOPT": None, "FWIT": None,
              "solver_gap": float(result.mip_gap) if getattr(result, "mip_gap", None) is not None else None,
              "regimes": None, "message": str(result.message)}
    if result.x is None:
        return output, m
    x = result.x
    output["requested"] = {w: float(x[q[w]]) for w in q}
    output["realized"] = {w: float(x[r[w]]) for w in r}
    output["R"] = float(sum(output["realized"].values()))
    output["regimes"] = {w: int(round(x[v])) for w, v in regimes.items()}
    Z = (output["R"] - 600) / 20
    fcoef = data["layer2"]["FOPT"]["coefficients"]
    output["FOPT"] = fcoef["intercept"] + sum(
        fcoef[f"r{i}"] * (output["realized"][w] - 80) / 20
        for i, w in enumerate(data["wells"], start=1)) + fcoef["Z2"] * evaluate_pwl(Z, data["pwl_functions"]["Z2"])
    fwit = data["layer2"]["FWIT"]["coefficients"]
    output["FWIT"] = fwit["intercept"] + fwit["Z"] * Z
    output["audit"] = audit(output, data, x, deficit, clipped, z2_var)
    return output, m


def audit(out, data, x, deficit, clipped, z2_var):
    q, r = out["requested"], out["realized"]
    Q = (sum(q.values()) - 600) / 20
    own = (q["INJECT3"] - 80) / 20
    d_err = r_err = 0.0
    for w in data["wells"]:
        co = data["layer1_deficit_models"][w]
        d = co.get("intercept", 0) + co.get("Q", 0)*Q
        if "own" in co:
            d += co["own"]*own
        if "own2" in co:
            d += co["own2"]*evaluate_pwl(own, data["pwl_functions"]["own2_INJECT3"])
        if "Q2" in co:
            d += co["Q2"]*evaluate_pwl(Q, data["pwl_functions"]["Q2"])
        d_err = max(d_err, abs(d - x[deficit[w]]))
        r_err = max(r_err, abs(r[w] - (q[w] - min(max(d, 0), q[w]))))
    ext = data["experimental_extension"]
    group = sum(q[w] for w in ext["wells"])
    return {"max_deficit_residual": d_err, "max_realized_residual": r_err,
            "Z2_residual": abs(x[z2_var] - evaluate_pwl((out["R"] - 600)/20, data["pwl_functions"]["Z2"])),
            "capacity_requested": sum(q.values()), "group_requested": group,
            "epsilon_slack": out["epsilon_FWIT"] - out["FWIT"]}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    output = {"status": "error", "epsilon_FWIT": args.epsilon, "requested": None,
              "realized": None, "R": None, "FOPT": None, "FWIT": None,
              "solver_gap": None, "regimes": None}
    try:
        if not math.isfinite(args.epsilon):
            raise ValueError("epsilon must be finite")
        data = json.loads(PUBLIC.read_text())
        output, _ = solve(args.epsilon, data)
    except Exception as exc:
        output["message"] = f"{type(exc).__name__}: {exc}"
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    print(output["status"])
    return 0 if output["status"] == "optimal" else 1


if __name__ == "__main__":
    raise SystemExit(main())
