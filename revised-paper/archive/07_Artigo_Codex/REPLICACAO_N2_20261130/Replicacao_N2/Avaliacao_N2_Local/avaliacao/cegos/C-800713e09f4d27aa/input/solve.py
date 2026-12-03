#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 instance, using SciPy/HiGHS."""

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.lo, self.hi = [], [], []

    def var(self, name, lower=-math.inf, upper=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lower)
        self.ub.append(1.0 if binary else upper)
        self.integrality.append(1 if binary else 0)
        return i

    def row(self, terms, lower=-math.inf, upper=math.inf):
        self.rows.append({i: float(v) for i, v in terms.items() if v})
        self.lo.append(lower)
        self.hi.append(upper)

    def eq(self, terms, value=0.0):
        self.row(terms, value, value)

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for k, row in enumerate(self.rows):
            for j, v in row.items():
                ii.append(k)
                jj.append(j)
                vv.append(v)
        matrix = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1.0
        return milp(c, integrality=np.array(self.integrality),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(matrix, self.lo, self.hi),
                    options={"mip_rel_gap": 1e-9})


def pwl(m, name, argument, nodes, values):
    """Union of closed interpolation segments; shared endpoints are allowed."""
    if len(nodes) != len(values) or len(nodes) < 2 or any(
        nodes[i] >= nodes[i + 1] for i in range(len(nodes) - 1)
    ):
        raise ValueError(f"Invalid PWL nodes: {name}")
    result = m.var(name)
    segments = len(nodes) - 1
    b = [m.var(f"{name}.segment[{j}]", binary=True) for j in range(segments)]
    t = [m.var(f"{name}.fraction[{j}]", 0, 1) for j in range(segments)]
    m.eq({j: 1 for j in b}, 1)
    for tj, bj in zip(t, b):
        m.row({tj: 1, bj: -1}, upper=0)
    xrow = {argument: 1}
    yrow = {result: 1}
    for j in range(segments):
        xrow[b[j]] = -nodes[j]
        xrow[t[j]] = -(nodes[j + 1] - nodes[j])
        yrow[b[j]] = -values[j]
        yrow[t[j]] = -(values[j + 1] - values[j])
    m.eq(xrow)
    m.eq(yrow)
    return result


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    fixed = data["decision_variables"]["fixed"]
    domains = data["decision_variables"]["domains"]
    p = data["pwl_functions"]
    q_min = sum(fixed[w] if w in fixed else domains[w][0] for w in wells)
    q_max = data["decision_variables"]["capacity_requested"]
    r_min = sum(data["realized_bounds"][w][0] for w in wells)
    r_max = min(q_max, sum(data["realized_bounds"][w][1] for w in wells))
    spans = {
        "Q2": ((q_min - 600) / 20, (q_max - 600) / 20),
        "own2_INJECT3": ((domains["INJECT3"][0] - 80) / 20,
                          (domains["INJECT3"][1] - 80) / 20),
        "Z2": ((r_min - 600) / 20, (r_max - 600) / 20),
    }
    for name, (lo, hi) in spans.items():
        nodes = p[name]["nodes"]
        if nodes[0] > lo + 1e-8 or nodes[-1] < hi - 1e-8:
            raise ValueError(f"Public PWL nodes fail to cover the valid {name} span")
    q = {}
    for well in wells:
        lo, hi = (fixed[well], fixed[well]) if well in fixed else domains[well]
        q[well] = m.var(f"q.{well}", lo, hi)
    m.row({v: 1 for v in q.values()}, upper=data["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    own2 = pwl(m, "PWL.own2_INJECT3", own3,
               **{k: data["pwl_functions"]["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = pwl(m, "PWL.Q2", Q,
             **{k: data["pwl_functions"]["Q2"][k] for k in ("nodes", "values")})

    d, r = {}, {}
    for well in wells:
        d[well] = m.var(f"deficit.{well}")
        r[well] = m.var(f"r.{well}")
        terms = {d[well]: 1}
        coeff = data["layer1_deficit_models"][well]
        for key, var in (("Q", Q), ("own", own3 if well == "INJECT3" else None),
                         ("own2", own2), ("Q2", Q2)):
            if key in coeff:
                if var is None:
                    own = m.var(f"own.{well}")
                    m.eq({own: 20, q[well]: -1}, -80)
                    var = own
                terms[var] = terms.get(var, 0) - coeff[key]
        m.eq(terms, coeff.get("intercept", 0))
        low, high = data["deficit_bounds"][well]
        qlow = fixed[well] if well in fixed else domains[well][0]
        if high >= qlow:
            raise ValueError(f"Public deficit bound does not prove clipping below q: {well}")
        if low > 0 or high < 0:
            raise ValueError(f"Invalid public deficit bounds: {well}")
        if low == high == 0:
            m.eq({r[well]: 1, q[well]: -1})
        else:
            c = m.var(f"clipped.{well}", 0, high)
            positive = m.var(f"clip_positive.{well}", binary=True)
            # c = max(d,0), justified by public d upper bound < q lower bound.
            m.row({c: 1, d[well]: -1}, lower=0)
            m.row({c: 1, positive: -high}, upper=0)
            m.row({c: 1, d[well]: -1, positive: -low}, upper=-low)
            m.eq({r[well]: 1, q[well]: -1, c: 1})

    extension = data.get("experimental_extension")
    regimes = {}
    if extension:
        group = extension["wells"]
        threshold = extension["regime_threshold"]
        for well in group:
            lower, upper = domains[well]
            y = m.var(f"regime.{well}", binary=True)
            regimes[well] = y
            # y=0: q<=T; y=1: q>=T. Both include equality.
            m.row({q[well]: 1, y: -(upper - threshold)}, upper=threshold)
            m.row({q[well]: 1, y: -(threshold - lower)}, lower=lower)
        m.row({regimes[w]: 1 for w in group}, upper=extension["max_high_regimes"])
        m.row({q[w]: 1 for w in group}, upper=extension["group_capacity"])

    R = m.var("R")
    m.eq({R: 1, **{v: -1 for v in r.values()}})
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = pwl(m, "PWL.Z2", Z,
             **{k: data["pwl_functions"]["Z2"][k] for k in ("nodes", "values")})
    fopt = m.var("FOPT")
    fcoef = data["layer2"]["FOPT"]["coefficients"]
    frow = {fopt: 1, Z2: -fcoef["Z2"]}
    for i, well in enumerate(wells, 1):
        frow[r[well]] = -fcoef[f"r{i}"] / 20
    m.eq(frow, fcoef["intercept"] - 80 * sum(fcoef[f"r{i}"] for i in range(1, 9)) / 20)
    fwit = m.var("FWIT")
    wcoef = data["layer2"]["FWIT"]["coefficients"]
    m.eq({fwit: 1, Z: -wcoef["Z"]}, wcoef["intercept"])
    m.row({fwit: 1}, upper=epsilon)
    return m, q, r, R, fopt, fwit, regimes


def interpolate(x, nodes, values):
    for i in range(len(nodes) - 1):
        if nodes[i] - 1e-8 <= x <= nodes[i + 1] + 1e-8:
            return values[i] + (values[i + 1] - values[i]) * (x - nodes[i]) / (nodes[i + 1] - nodes[i])
    raise ValueError(f"PWL argument outside public nodes: {x}")


def verify(data, result):
    """Recompute public equations outside the MILP rows, with numeric tolerance."""
    q = result["requested"]
    r = result["realized"]
    Q = (sum(q.values()) - 600) / 20
    own3 = (q["INJECT3"] - 80) / 20
    p = data["pwl_functions"]
    own2 = interpolate(own3, p["own2_INJECT3"]["nodes"], p["own2_INJECT3"]["values"])
    Q2 = interpolate(Q, p["Q2"]["nodes"], p["Q2"]["values"])
    errors = []
    for well, coeff in data["layer1_deficit_models"].items():
        own = (q[well] - 80) / 20
        deficit = (coeff.get("intercept", 0) + coeff.get("Q", 0) * Q
                   + coeff.get("own", 0) * own + coeff.get("own2", 0) * own2
                   + coeff.get("Q2", 0) * Q2)
        expected = q[well] - min(max(deficit, 0), q[well])
        if abs(expected - r[well]) > 2e-5:
            errors.append(f"realized.{well}: {r[well]} vs {expected}")
    R = sum(r.values())
    Z = (R - 600) / 20
    Z2 = interpolate(Z, p["Z2"]["nodes"], p["Z2"]["values"])
    fc = data["layer2"]["FOPT"]["coefficients"]
    FOPT = fc["intercept"] + sum(fc[f"r{i}"] * ((r[w] - 80) / 20)
                                       for i, w in enumerate(data["wells"], 1)) + fc["Z2"] * Z2
    wc = data["layer2"]["FWIT"]["coefficients"]
    FWIT = wc["intercept"] + wc["Z"] * Z
    for label, actual, expected, tol in (("R", result["R"], R, 2e-5),
                                         ("FOPT", result["FOPT"], FOPT, 0.02),
                                         ("FWIT", result["FWIT"], FWIT, 0.02)):
        if abs(actual - expected) > tol:
            errors.append(f"{label}: {actual} vs {expected}")
    if sum(q.values()) > data["decision_variables"]["capacity_requested"] + 2e-5:
        errors.append("requested capacity exceeded")
    if FWIT > result["epsilon_FWIT"] + 0.02:
        errors.append("epsilon exceeded")
    ext = data.get("experimental_extension")
    if ext:
        group = ext["wells"]
        y = result["regimes"]
        if sum(y.values()) > ext["max_high_regimes"] or sum(q[w] for w in group) > ext["group_capacity"] + 2e-5:
            errors.append("experimental group restriction violated")
        for well in group:
            if (y[well] == 0 and q[well] > ext["regime_threshold"] + 2e-5) or (
                y[well] == 1 and q[well] < ext["regime_threshold"] - 2e-5
            ):
                errors.append(f"regime.{well} violated")
    return errors


def run(epsilon):
    if not math.isfinite(epsilon):
        raise ValueError("epsilon must be finite")
    source_bytes = SOURCE.read_bytes()
    data = json.loads(source_bytes)
    if data["schema"] != "p2-public-problem-v3-semantic-closed":
        raise ValueError("Unexpected public problem schema")
    model, q, r, R, fopt, fwit, regimes = build(data, epsilon)
    answer = model.solve(fopt)
    result = {"status": "optimal" if answer.status == 0 else
              "infeasible" if answer.status == 2 else "solver_error",
              "epsilon_FWIT": epsilon, "requested": None, "realized": None,
              "R": None, "FOPT": None, "FWIT": None, "solver_gap": None}
    if regimes:
        result["regimes"] = None
    result["source_sha256"] = hashlib.sha256(source_bytes).hexdigest()
    result["solver_message"] = answer.message
    if answer.x is not None:
        x = answer.x
        result.update(requested={w: float(x[v]) for w, v in q.items()},
                      realized={w: float(x[v]) for w, v in r.items()},
                      R=float(x[R]), FOPT=float(x[fopt]), FWIT=float(x[fwit]),
                      solver_gap=float(answer.mip_gap) if answer.mip_gap is not None else None)
        if regimes:
            result["regimes"] = {w: int(round(x[v])) for w, v in regimes.items()}
        errors = verify(data, result)
        result["verification"] = {"passed": not errors, "errors": errors}
        if errors:
            result["status"] = "verification_error"
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    try:
        result = run(args.epsilon)
    except Exception as exc:
        result = {"status": "error", "epsilon_FWIT": args.epsilon if math.isfinite(args.epsilon) else None,
                  "requested": None, "realized": None, "R": None, "FOPT": None,
                  "FWIT": None, "solver_gap": None, "regimes": None,
                  "error": f"{type(exc).__name__}: {exc}"}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if result["status"] not in ("optimal", "infeasible"):
        print(result.get("error", result.get("solver_message", result["status"])), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
