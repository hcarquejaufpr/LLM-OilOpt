#!/usr/bin/env python3
"""Exact MILP for the public P2 instance. No data beyond the public JSON is read."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "shared" / "problema_p2_public.json").read_text())
SCALE = 100000.0


class Model:
    def __init__(self):
        self.vars = []
        self.rows = []
        self.objective = {}

    def var(self, name, lb=-math.inf, ub=math.inf, binary=False):
        idx = len(self.vars)
        self.vars.append({"name": name, "lower": lb, "upper": ub,
                          "type": "binary" if binary else "continuous"})
        return idx

    def row(self, name, terms, lb=-math.inf, ub=math.inf):
        clean = {str(i): float(v) for i, v in terms.items() if v != 0}
        self.rows.append({"name": name, "coefficients": clean,
                          "lower": lb, "upper": ub})

    def eq(self, name, terms, rhs):
        self.row(name, terms, rhs, rhs)

    def pwl(self, label, argument, value, spec):
        nodes, values = spec["nodes"], spec["values"]
        segments = []
        fractions = []
        for j in range(len(nodes) - 1):
            s = self.var(f"{label}.segment[{j}]", 0, 1, True)
            w = self.var(f"{label}.fraction[{j}]", 0, 1)
            segments.append(s)
            fractions.append(w)
            self.row(f"{label}.fraction_active[{j}]", {w: 1, s: -1}, ub=0)
        self.eq(f"{label}.choose_segment", {s: 1 for s in segments}, 1)
        xrow = {argument: 1}
        yrow = {value: 1}
        for j, (s, w) in enumerate(zip(segments, fractions)):
            xrow[s] = -nodes[j]
            xrow[w] = -(nodes[j + 1] - nodes[j])
            yrow[s] = -values[j]
            yrow[w] = -(values[j + 1] - values[j])
        self.eq(f"{label}.argument", xrow, 0)
        self.eq(f"{label}.value", yrow, 0)

    def scipy(self):
        ri, ci, val = [], [], []
        for k, row in enumerate(self.rows):
            for i, v in row["coefficients"].items():
                ri.append(k)
                ci.append(int(i))
                val.append(v)
        a = coo_matrix((val, (ri, ci)), shape=(len(self.rows), len(self.vars))).tocsr()
        lower = np.array([v["lower"] for v in self.vars])
        upper = np.array([v["upper"] for v in self.vars])
        cl = np.array([row["lower"] for row in self.rows])
        cu = np.array([row["upper"] for row in self.rows])
        c = np.zeros(len(self.vars))
        for i, v in self.objective.items():
            c[i] = -v
        integrality = np.array([int(v["type"] == "binary") for v in self.vars])
        return c, integrality, Bounds(lower, upper), LinearConstraint(a, cl, cu)

    def serializable(self, epsilon):
        def finite(x):
            return x if math.isfinite(x) else None
        return {
            "source": "shared/problema_p2_public.json",
            "epsilon_FWIT": epsilon,
            "objective_sense": "maximize",
            "objective": {str(k): v for k, v in self.objective.items()},
            "objective_scale": SCALE,
            "variables": [{**v, "lower": finite(v["lower"]),
                           "upper": finite(v["upper"])} for v in self.vars],
            "rows": [{**row, "lower": finite(row["lower"]),
                      "upper": finite(row["upper"])} for row in self.rows],
        }


def build(epsilon):
    m = Model()
    names = DATA["wells"]
    dom = DATA["decision_variables"]["domains"]
    q = {}
    for name in names:
        lo, hi = ([79.5, 79.5] if name == "INJECT1" else dom[name])
        q[name] = m.var(f"q.{name}", lo, hi)
    r = {name: m.var(f"r.{name}") for name in names}
    Q, Z, own3 = (m.var(x) for x in ("Q", "Z", "own.INJECT3"))
    own2, Q2, Z2 = (m.var(x) for x in ("PWL.own2_INJECT3", "PWL.Q2", "PWL.Z2"))
    F = m.var("FOPT_scaled")
    m.row("requested_capacity", {i: 1 for i in q.values()}, ub=636)
    m.eq("Q_definition", {Q: 20, **{i: -1 for i in q.values()}}, -600)
    m.eq("Z_definition", {Z: 20, **{i: -1 for i in r.values()}}, -600)
    m.eq("own3_definition", {own3: 20, q["INJECT3"]: -1}, -80)
    m.pwl("own2_INJECT3", own3, own2, DATA["pwl_functions"]["own2_INJECT3"])
    m.pwl("Q2", Q, Q2, DATA["pwl_functions"]["Q2"])
    m.pwl("Z2", Z, Z2, DATA["pwl_functions"]["Z2"])

    regimes = {}
    for name in names:
        co = DATA["layer1_deficit_models"][name]
        if not co:
            m.eq(f"realized.{name}", {r[name]: 1, q[name]: -1}, 0)
            continue
        d = m.var(f"deficit.{name}")
        t = m.var(f"clipped_deficit.{name}", 0)
        y = m.var(f"regime.{name}", 0, 1, True)
        regimes[name] = y
        row = {d: 1}
        rhs = co.get("intercept", 0.0) - 4 * co.get("own", 0.0)
        if "own" in co:
            row[q[name]] = -co["own"] / 20
        for key, var in (("Q", Q), ("own2", own2), ("Q2", Q2)):
            if key in co:
                row[var] = -co[key]
        m.eq(f"deficit_definition.{name}", row, rhs)
        L, U = DATA["deficit_bounds"][name]
        m.row(f"clip_ge_deficit.{name}", {t: 1, d: -1}, lb=0)
        m.row(f"clip_le_deficit_or_zero.{name}",
              {t: 1, d: -1, y: -L}, ub=-L)
        m.row(f"clip_le_positive.{name}", {t: 1, y: -U}, ub=0)
        m.eq(f"realized.{name}", {r[name]: 1, q[name]: -1, t: 1}, 0)

    fco = DATA["layer2"]["FOPT"]["coefficients"]
    frow = {F: 1, Z2: -fco["Z2"] / SCALE}
    rhs = fco["intercept"] / SCALE
    for j, name in enumerate(names, 1):
        beta = fco[f"r{j}"]
        frow[r[name]] = -beta / (20 * SCALE)
        rhs -= 4 * beta / SCALE
    m.eq("FOPT_definition_scaled", frow, rhs)
    fw = DATA["layer2"]["FWIT"]["coefficients"]
    m.row("FWIT_epsilon", {Z: 1},
          ub=(epsilon - fw["intercept"]) / fw["Z"])
    m.objective[F] = 1
    return m, q, r, Q, Z, F, regimes


def interp(x, spec):
    nodes, values = spec["nodes"], spec["values"]
    tol = 1e-7
    if x < nodes[0] - tol or x > nodes[-1] + tol:
        raise ValueError(f"PWL argument {x} outside [{nodes[0]}, {nodes[-1]}]")
    x = min(max(x, nodes[0]), nodes[-1])
    j = min(max(int(np.searchsorted(nodes, x, side="right")) - 1, 0), len(nodes) - 2)
    t = (x - nodes[j]) / (nodes[j + 1] - nodes[j])
    return values[j] + t * (values[j + 1] - values[j])


def evaluate(requested):
    Q = (sum(requested.values()) - 600) / 20
    p = DATA["pwl_functions"]
    own2 = interp((requested["INJECT3"] - 80) / 20, p["own2_INJECT3"])
    Q2 = interp(Q, p["Q2"])
    realized, deficits = {}, {}
    for name in DATA["wells"]:
        co = DATA["layer1_deficit_models"][name]
        own = (requested[name] - 80) / 20
        d = (co.get("intercept", 0) + co.get("own", 0) * own
             + co.get("Q", 0) * Q + co.get("own2", 0) * own2
             + co.get("Q2", 0) * Q2)
        deficits[name] = d
        realized[name] = requested[name] - min(max(d, 0), requested[name])
    Z = (sum(realized.values()) - 600) / 20
    Z2 = interp(Z, p["Z2"])
    fc = DATA["layer2"]["FOPT"]["coefficients"]
    fopt = fc["intercept"] + fc["Z2"] * Z2
    for j, name in enumerate(DATA["wells"], 1):
        fopt += fc[f"r{j}"] * (realized[name] - 80) / 20
    wc = DATA["layer2"]["FWIT"]["coefficients"]
    fwit = wc["intercept"] + wc["Z"] * Z
    return realized, deficits, fopt, fwit


def solve(epsilon, export_model=None):
    m, q, r, Q, Z, F, regimes = build(epsilon)
    if export_model:
        Path(export_model).write_text(json.dumps(m.serializable(epsilon), indent=2) + "\n")
    c, integrality, bounds, constraints = m.scipy()
    result = milp(c, integrality=integrality, bounds=bounds,
                  constraints=constraints, options={"mip_rel_gap": 1e-9})
    statuses = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}
    output = {"status": statuses.get(result.status, "error"),
              "epsilon_FWIT": epsilon, "requested": None, "realized": None,
              "R": None, "FOPT": None, "FWIT": None,
              "solver_gap": getattr(result, "mip_gap", None)}
    if result.x is not None:
        requested = {name: float(result.x[i]) for name, i in q.items()}
        for name, (lo, hi) in DATA["decision_variables"]["domains"].items():
            if lo - 1e-7 <= requested[name] < lo:
                requested[name] = lo
            if hi < requested[name] <= hi + 1e-7:
                requested[name] = hi
        realized, deficits, fopt, fwit = evaluate(requested)
        output.update(requested=requested, realized=realized,
                      R=sum(realized.values()), FOPT=fopt, FWIT=fwit,
                      regimes={name: int(round(result.x[regimes[name]]))
                               if name in regimes else 0 for name in DATA["wells"]})
        output["verification"] = {
            "max_realized_residual": max(abs(realized[name] - result.x[i])
                                         for name, i in r.items()),
            "FOPT_residual": abs(fopt / SCALE - result.x[F]) * SCALE,
            "FWIT_excess": max(0, fwit - epsilon),
            "capacity_excess": max(0, sum(requested.values()) - 636),
            "domain_excess": max(max(DATA["decision_variables"]["domains"][name][0] - requested[name],
                                     requested[name] - DATA["decision_variables"]["domains"][name][1], 0)
                                 for name in DATA["decision_variables"]["domains"]),
            "regime_consistent": all((deficits[name] >= -1e-6 if output["regimes"][name]
                                      else deficits[name] <= 1e-6)
                                     for name in regimes),
        }
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--export-model")
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    try:
        result = solve(args.epsilon, args.export_model)
        Path(args.output).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        print(json.dumps({"status": result["status"], "output": args.output}))
    except Exception as exc:
        result = {"status": "error", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "error": str(exc)}
        Path(args.output).write_text(json.dumps(result, indent=2) + "\n")
        print(json.dumps({"status": "error", "error": str(exc)}))


if __name__ == "__main__":
    main()
