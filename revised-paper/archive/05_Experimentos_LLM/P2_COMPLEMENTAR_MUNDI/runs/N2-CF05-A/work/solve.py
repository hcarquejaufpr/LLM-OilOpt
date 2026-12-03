#!/usr/bin/env python3
"""Exact MILP for the public P2 model. Requires SciPy with HiGHS."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


DATA_PATH = Path(__file__).resolve().parent / "shared" / "problema_p2_public.json"


class LinearModel:
    def __init__(self):
        self.names, self.lo, self.hi, self.integer = [], [], [], []
        self.rows, self.row_lo, self.row_hi = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lo.append(0.0 if binary else lo)
        self.hi.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({k: v for k, v in terms.items() if v != 0})
        self.row_lo.append(lo)
        self.row_hi.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def le(self, terms, rhs):
        self.row(terms, hi=rhs)

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                ii.append(i)
                jj.append(j)
                vv.append(value)
        a = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1.0
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lo, self.hi),
                    constraints=LinearConstraint(a, self.row_lo, self.row_hi),
                    options={"mip_rel_gap": 1e-10})


def pwl(model, name, argument, spec):
    """Disaggregated segment formulation; graph includes both end nodes."""
    nodes, values = spec["nodes"], spec["values"]
    assert len(nodes) == len(values) and len(nodes) > 1
    assert all(nodes[j] < nodes[j + 1] for j in range(len(nodes) - 1))
    output = model.var(name)
    segment = [model.var(f"{name}_segment_{j}", binary=True)
               for j in range(len(nodes) - 1)]
    fraction = [model.var(f"{name}_fraction_{j}", lo=0)
                for j in range(len(nodes) - 1)]
    model.eq({s: 1 for s in segment}, 1)
    for s, t in zip(segment, fraction):
        model.le({t: 1, s: -1}, 0)
    xrow, yrow = {argument: 1}, {output: 1}
    for j, (s, t) in enumerate(zip(segment, fraction)):
        xrow[s] = -nodes[j]
        xrow[t] = -(nodes[j + 1] - nodes[j])
        yrow[s] = -values[j]
        yrow[t] = -(values[j + 1] - values[j])
    model.eq(xrow, 0)
    model.eq(yrow, 0)
    return output


def build(data, epsilon, experimental):
    m = LinearModel()
    wells = data["wells"]
    fixed = data["decision_variables"]["fixed"]
    domains = data["decision_variables"]["domains"]
    q = {w: m.var(f"q_{w}", *(domains[w] if w in domains else (fixed[w], fixed[w])))
         for w in wells}
    m.le({v: 1 for v in q.values()}, data["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var("own_INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    own2 = pwl(m, "own2_INJECT3", own3, data["pwl_functions"]["own2_INJECT3"])
    Q2 = pwl(m, "Q2", Q, data["pwl_functions"]["Q2"])

    r = {}
    for w in wells:
        r[w] = m.var(f"r_{w}")
        terms = data["layer1_deficit_models"][w]
        if not terms:
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d = m.var(f"deficit_{w}")
        row = {d: 1}
        for feature, index in (("Q", Q), ("own", own3), ("own2", own2), ("Q2", Q2)):
            if feature in terms:
                if feature == "own" and w != "INJECT3":
                    # own_i = (q_i - 80)/20, substituted in the linear equation.
                    row[q[w]] = row.get(q[w], 0) - terms[feature] / 20
                else:
                    row[index] = row.get(index, 0) - terms[feature]
        rhs = terms.get("intercept", 0)
        if "own" in terms and w != "INJECT3":
            rhs -= 4 * terms["own"]
        m.eq(row, rhs)

        # Published bounds only supply valid M constants. They are not model rows.
        lower, upper = data["deficit_bounds"][w]
        # All public deficit upper bounds are strictly below the corresponding
        # requested-rate lower bound, hence clip(d,0,q) = max(0,d).
        qlower = domains[w][0] if w in domains else fixed[w]
        if not upper < qlower:
            raise ValueError(f"Cannot simplify upper clipping branch for {w}")
        c = m.var(f"clipped_deficit_{w}")
        b = m.var(f"positive_deficit_{w}", binary=True)
        m.row({c: 1}, lo=0)
        m.row({c: 1, d: -1}, lo=0)
        m.le({c: 1, b: -upper}, 0)
        m.le({c: 1, d: -1, b: -lower}, -lower)
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)

    Z = m.var("Z")
    m.eq({Z: 20, **{v: -1 for v in r.values()}}, -600)
    Z2 = pwl(m, "Z2", Z, data["pwl_functions"]["Z2"])
    FOPT, FWIT = m.var("FOPT"), m.var("FWIT")
    opt = data["layer2"]["FOPT"]["coefficients"]
    optrow = {FOPT: 1, Z2: -opt["Z2"]}
    for i, w in enumerate(wells, 1):
        optrow[r[w]] = -opt[f"r{i}"] / 20
    m.eq(optrow, opt["intercept"] - 4 * sum(opt[f"r{i}"] for i in range(1, 9)))
    wit = data["layer2"]["FWIT"]["coefficients"]
    m.eq({FWIT: 1, Z: -wit["Z"]}, wit["intercept"])
    m.le({FWIT: 1}, epsilon)

    regimes = {}
    if experimental:
        ext = data["experimental_extension"]
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            y = m.var(f"regime_{w}", binary=True)
            regimes[w] = y
            low, high = domains[w]
            m.le({q[w]: 1, y: -(high - threshold)}, threshold)
            m.le({q[w]: -1, y: threshold - low}, -low)
        m.le({regimes[w]: 1 for w in ext["wells"]}, ext["max_high_regimes"])
        m.le({q[w]: 1 for w in ext["wells"]}, ext["group_capacity"])
    return m, q, r, FOPT, FWIT, regimes


def interpolate(x, spec):
    nodes, values = spec["nodes"], spec["values"]
    if x < nodes[0] - 1e-7 or x > nodes[-1] + 1e-7:
        raise ValueError("PWL argument outside public nodes")
    for j in range(len(nodes) - 1):
        if x <= nodes[j + 1] + 1e-7:
            t = (x - nodes[j]) / (nodes[j + 1] - nodes[j])
            return values[j] + t * (values[j + 1] - values[j])
    raise AssertionError


def audit(data, requested, realized):
    Q = (sum(requested.values()) - 600) / 20
    pw = data["pwl_functions"]
    residuals = {}
    for w in data["wells"]:
        f = data["layer1_deficit_models"][w]
        own = (requested[w] - 80) / 20
        d = f.get("intercept", 0) + f.get("Q", 0) * Q + f.get("own", 0) * own
        if "own2" in f:
            d += f["own2"] * interpolate(own, pw["own2_INJECT3"])
        if "Q2" in f:
            d += f["Q2"] * interpolate(Q, pw["Q2"])
        expected = requested[w] - min(max(d, 0), requested[w])
        residuals[w] = abs(realized[w] - expected)
    return max(residuals.values())


def run(epsilon, experimental=False):
    data = json.loads(DATA_PATH.read_text())
    model, q, r, FOPT, FWIT, regimes = build(data, epsilon, experimental)
    result = model.solve(FOPT)
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "solver_error"}.get(result.status, "solver_error")
    out = {"status": status, "epsilon_FWIT": epsilon, "requested": None,
           "realized": None, "R": None, "FOPT": None, "FWIT": None,
           "solver_gap": None}
    if experimental:
        out["regimes"] = None
    if result.x is not None:
        x = result.x
        out["requested"] = {w: float(x[k]) for w, k in q.items()}
        out["realized"] = {w: float(x[k]) for w, k in r.items()}
        out["R"] = float(sum(out["realized"].values()))
        out["FOPT"] = float(x[FOPT])
        out["FWIT"] = float(x[FWIT])
        out["solver_gap"] = float(getattr(result, "mip_gap", math.nan))
        if experimental:
            out["regimes"] = {w: int(round(x[k])) for w, k in regimes.items()}
        residual = audit(data, out["requested"], out["realized"])
        if residual > 2e-5 or out["FWIT"] > epsilon + 2e-5:
            out["status"] = "validation_error"
            out["validation_residual"] = residual
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--experimental-regimes", action="store_true")
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("--epsilon must be finite")
    try:
        output = run(args.epsilon, args.experimental_regimes)
    except Exception as exc:
        output = {"status": "error", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "error": f"{type(exc).__name__}: {exc}"}
        if args.experimental_regimes:
            output["regimes"] = None
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
