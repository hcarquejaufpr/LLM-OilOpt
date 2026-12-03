#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 v3 problem."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


DATA = Path(__file__).resolve().parent / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.columns, self.values = [], [], []
        self.row_lower, self.row_upper = [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, terms, lo=-math.inf, hi=math.inf):
        k = len(self.row_lower)
        for i, a in terms.items():
            if a:
                self.rows.append(k)
                self.columns.append(i)
                self.values.append(a)
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, argument, nodes, values):
        """One active closed segment; adjacent segments share their endpoint."""
        assert len(nodes) == len(values) >= 2
        assert all(b > a for a, b in zip(nodes, nodes[1:]))
        value = self.var(name)
        active, fraction = [], []
        for j in range(len(nodes) - 1):
            active.append(self.var(f"{name}_segment_{j}", binary=True))
            fraction.append(self.var(f"{name}_fraction_{j}", 0, 1))
            self.row({fraction[-1]: 1, active[-1]: -1}, hi=0)
        self.eq({i: 1 for i in active}, 1)
        xrow = {argument: 1}
        yrow = {value: 1}
        for j, (a, t) in enumerate(zip(active, fraction)):
            xrow[a] = -nodes[j]
            xrow[t] = -(nodes[j + 1] - nodes[j])
            yrow[a] = -values[j]
            yrow[t] = -(values[j + 1] - values[j])
        self.eq(xrow, 0)
        self.eq(yrow, 0)
        return value

    def solve(self, objective):
        matrix = coo_matrix(
            (self.values, (self.rows, self.columns)),
            shape=(len(self.row_lower), len(self.names)),
        ).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1
        return milp(
            c,
            integrality=np.asarray(self.integer),
            bounds=Bounds(self.lower, self.upper),
            constraints=LinearConstraint(matrix, self.row_lower, self.row_upper),
            options={"mip_rel_gap": 1e-9},
        )


def interpolate(x, nodes, values):
    tolerance = 1e-7
    if x < nodes[0] - tolerance or x > nodes[-1] + tolerance:
        raise ValueError("PWL argument outside public node interval")
    x = min(max(x, nodes[0]), nodes[-1])
    j = min(max(int(np.searchsorted(nodes, x, side="right")) - 1, 0), len(nodes) - 2)
    t = (x - nodes[j]) / (nodes[j + 1] - nodes[j])
    return values[j] + t * (values[j + 1] - values[j])


def evaluate(data, requested):
    wells = data["wells"]
    qsum = sum(requested.values())
    Q = (qsum - 600) / 20
    own3 = (requested["INJECT3"] - 80) / 20
    functions = data["pwl_functions"]
    own2 = interpolate(own3, **{k: functions["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = interpolate(Q, **{k: functions["Q2"][k] for k in ("nodes", "values")})
    deficits, realized = {}, {}
    for well in wells:
        coefficients = data["layer1_deficit_models"][well]
        own = (requested[well] - 80) / 20
        d = (coefficients.get("intercept", 0)
             + coefficients.get("own", 0) * own
             + coefficients.get("Q", 0) * Q
             + coefficients.get("own2", 0) * own2
             + coefficients.get("Q2", 0) * Q2)
        deficits[well] = d
        realized[well] = requested[well] - min(max(d, 0), requested[well])
    R = sum(realized.values())
    Z = (R - 600) / 20
    Z2 = interpolate(Z, **{k: functions["Z2"][k] for k in ("nodes", "values")})
    fc = data["layer2"]["FOPT"]["coefficients"]
    FOPT = fc["intercept"] + sum(fc[f"r{i}"] * (realized[w] - 80) / 20 for i, w in enumerate(wells, 1)) + fc["Z2"] * Z2
    wc = data["layer2"]["FWIT"]["coefficients"]
    FWIT = wc["intercept"] + wc["Z"] * Z
    return {"realized": realized, "deficits": deficits, "R": R, "FOPT": FOPT, "FWIT": FWIT,
            "Q": Q, "Z": Z, "own2": own2, "Q2": Q2, "Z2": Z2}


def run(epsilon):
    data = json.loads(DATA.read_text())
    m = Model()
    wells = data["wells"]
    domains = data["decision_variables"]["domains"]
    q = {w: m.var(f"q_{w}", *([data["decision_variables"]["fixed"][w]] * 2 if w in data["decision_variables"]["fixed"] else domains[w])) for w in wells}
    r = {w: m.var(f"r_{w}") for w in wells}
    qsum, R, Q, Z = [m.var(n) for n in ("requested_total", "R", "Q", "Z")]
    m.eq({qsum: 1, **{q[w]: -1 for w in wells}}, 0)
    m.row({qsum: 1}, hi=data["decision_variables"]["capacity_requested"])
    m.eq({Q: 1, qsum: -1 / 20}, -30)
    m.eq({R: 1, **{r[w]: -1 for w in wells}}, 0)
    m.eq({Z: 1, R: -1 / 20}, -30)

    own = {}
    for w in ("INJECT3", "INJECT6", "INJECT7", "INJECT8"):
        own[w] = m.var(f"own_{w}")
        m.eq({own[w]: 1, q[w]: -1 / 20}, -4)
    pwl = data["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", own["INJECT3"], pwl["own2_INJECT3"]["nodes"], pwl["own2_INJECT3"]["values"])
    Q2 = m.pwl("Q2", Q, pwl["Q2"]["nodes"], pwl["Q2"]["values"])
    Z2 = m.pwl("Z2", Z, pwl["Z2"]["nodes"], pwl["Z2"]["values"])

    for w in wells:
        coefficients = data["layer1_deficit_models"][w]
        if not coefficients:
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d = m.var(f"deficit_{w}")
        c = m.var(f"clip_{w}", 0)
        positive = m.var(f"positive_{w}", binary=True)
        terms = {d: 1}
        for name, variable in (("own", own.get(w)), ("Q", Q), ("own2", own2), ("Q2", Q2)):
            if name in coefficients:
                terms[variable] = -coefficients[name]
        m.eq(terms, coefficients.get("intercept", 0))
        lo, hi = data["deficit_bounds"][w]
        if not (lo < 0 < hi < (data["decision_variables"]["fixed"].get(w) or domains[w][0])):
            raise ValueError(f"Auxiliary clipping bounds invalid for {w}")
        # These constants do not bound d or r as model variables.
        m.row({d: 1, c: -1}, hi=0)
        m.row({c: 1, positive: -hi}, hi=0)
        m.row({c: 1, d: -1, positive: -lo}, hi=-lo)
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)

    extension = data["experimental_extension"]
    regimes = {}
    for w in extension["wells"]:
        y = m.var(f"regime_{w}", binary=True)
        regimes[w] = y
        lo, hi = domains[w]
        threshold = extension["regime_threshold"]
        m.row({q[w]: 1, y: -(hi - threshold)}, hi=threshold)
        m.row({q[w]: 1, y: -(threshold - lo)}, lo=lo)
    m.row({regimes[w]: 1 for w in regimes}, hi=extension["max_high_regimes"])
    m.row({q[w]: 1 for w in regimes}, hi=extension["group_capacity"])

    fc = data["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    m.eq({FOPT: 1, **{r[w]: -fc[f"r{i}"] / 20 for i, w in enumerate(wells, 1)}, Z2: -fc["Z2"]},
         fc["intercept"] - 4 * sum(fc[f"r{i}"] for i in range(1, len(wells) + 1)))
    wc = data["layer2"]["FWIT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.eq({FWIT: 1, Z: -wc["Z"]}, wc["intercept"])
    m.row({FWIT: 1}, hi=epsilon)
    result = m.solve(FOPT)
    statuses = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}
    output = {"status": statuses.get(result.status, "error"), "epsilon_FWIT": epsilon,
              "requested": None, "realized": None, "R": None, "FOPT": None,
              "FWIT": None, "solver_gap": None, "regimes": None}
    if result.x is not None:
        requested = {w: float(result.x[q[w]]) for w in wells}
        calculated = evaluate(data, requested)
        output.update(requested=requested, realized=calculated["realized"], R=calculated["R"],
                      FOPT=calculated["FOPT"], FWIT=calculated["FWIT"],
                      solver_gap=float(result.mip_gap) if result.mip_gap is not None else None,
                      regimes={w: int(round(result.x[regimes[w]])) for w in regimes})
        output["verification"] = {
            "max_realized_residual": float(max(abs(result.x[r[w]] - calculated["realized"][w]) for w in wells)),
            "FOPT_residual": float(abs(result.x[FOPT] - calculated["FOPT"])),
            "FWIT_residual": float(abs(result.x[FWIT] - calculated["FWIT"])),
            "epsilon_residual": float(max(0, calculated["FWIT"] - epsilon)),
        }
    else:
        output["message"] = result.message
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("--epsilon must be finite")
    try:
        output = run(args.epsilon)
    except Exception as exc:
        output = {"status": "error", "epsilon_FWIT": args.epsilon, "requested": None,
                  "realized": None, "R": None, "FOPT": None, "FWIT": None,
                  "solver_gap": None, "regimes": None, "message": str(exc)}
    args.output.write_text(json.dumps(output, indent=2, ensure_ascii=False) + "\n")
    if output["status"] == "error":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
