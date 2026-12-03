#!/usr/bin/env python3
"""Exact mixed-integer linear model of the public P2 instance."""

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
        self.lower = []
        self.upper = []
        self.integrality = []
        self.rows = []
        self.row_lower = []
        self.row_upper = []
        self.row_names = []

    def var(self, name, lower=-math.inf, upper=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lower)
        self.upper.append(1.0 if binary else upper)
        self.integrality.append(1 if binary else 0)
        return i

    def row(self, name, terms, lower=-math.inf, upper=math.inf):
        self.row_names.append(name)
        self.rows.append({i: v for i, v in terms.items() if v != 0})
        self.row_lower.append(lower)
        self.row_upper.append(upper)

    def eq(self, name, terms, value=0.0):
        self.row(name, terms, value, value)

    def pwl(self, name, argument, nodes, values):
        """One selected segment and its local continuous coordinate."""
        assert len(nodes) == len(values) and len(nodes) > 1
        assert all(a < b for a, b in zip(nodes, nodes[1:]))
        y = [self.var(f"{name}.segment[{j}]", binary=True)
             for j in range(len(nodes) - 1)]
        t = [self.var(f"{name}.fraction[{j}]", lower=0.0)
             for j in range(len(nodes) - 1)]
        v = self.var(f"{name}.value")
        self.eq(f"{name}.one_segment", {j: 1.0 for j in y}, 1.0)
        for j in range(len(y)):
            self.row(f"{name}.fraction_active[{j}]", {t[j]: 1.0, y[j]: -1.0}, upper=0.0)
        self.eq(f"{name}.argument", {argument: 1.0,
                **{y[j]: -nodes[j] for j in range(len(y))},
                **{t[j]: -(nodes[j+1]-nodes[j]) for j in range(len(y))}})
        self.eq(f"{name}.ordinate", {v: 1.0,
                **{y[j]: -values[j] for j in range(len(y))},
                **{t[j]: -(values[j+1]-values[j]) for j in range(len(y))}})
        return v

    def matrices(self):
        ri, ci, vv = [], [], []
        for k, row in enumerate(self.rows):
            for i, value in row.items():
                ri.append(k)
                ci.append(i)
                vv.append(value)
        a = coo_array((np.array(vv, dtype=float),
                       (np.array(ri, dtype=np.int32), np.array(ci, dtype=np.int32))),
                      shape=(len(self.rows), len(self.names))).tocsr()
        return Bounds(np.array(self.lower), np.array(self.upper)), LinearConstraint(
            a, np.array(self.row_lower), np.array(self.row_upper))


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    fixed = data["decision_variables"]["fixed"]
    domains = data["decision_variables"]["domains"]
    q = {}
    r = {}
    d = {}
    regimes = {}
    for w in wells:
        lo, hi = ([fixed[w], fixed[w]] if w in fixed else domains[w])
        q[w] = m.var(f"q.{w}", lo, hi)
        r[w] = m.var(f"r.{w}")
        d[w] = m.var(f"deficit.{w}")
    Q = m.var("Q")
    Z = m.var("Z")
    R = m.var("R")
    FOPT = m.var("FOPT")
    FWIT = m.var("FWIT")
    m.row("requested_capacity", {q[w]: 1.0 for w in wells},
          upper=data["decision_variables"]["capacity_requested"])
    m.eq("Q_normalization", {Q: 20.0, **{q[w]: -1.0 for w in wells}}, -600.0)
    own3 = m.var("own.INJECT3")
    m.eq("own3_normalization", {own3: 20.0, q["INJECT3"]: -1.0}, -80.0)
    pw = data["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", own3, **{k: pw["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = m.pwl("Q2", Q, pw["Q2"]["nodes"], pw["Q2"]["values"])
    for w in wells:
        model = data["layer1_deficit_models"][w]
        terms = {d[w]: 1.0}
        if "Q" in model:
            terms[Q] = -model["Q"]
        if "Q2" in model:
            terms[Q2] = -model["Q2"]
        if "own" in model:
            # Only INJECT3 uses an own feature in this public instance.
            if w == "INJECT3":
                terms[own3] = -model["own"]
            else:
                own = m.var(f"own.{w}")
                m.eq(f"own_normalization.{w}", {own: 20.0, q[w]: -1.0}, -80.0)
                terms[own] = -model["own"]
        if "own2" in model:
            terms[own2] = -model["own2"]
        m.eq(f"deficit_definition.{w}", terms, model.get("intercept", 0.0))
        lo, hi = data["deficit_bounds"][w]
        qlo = fixed[w] if w in fixed else domains[w][0]
        if hi >= qlo:
            raise ValueError(f"Cannot omit upper clipping branch for {w}")
        if lo == hi == 0.0:
            m.eq(f"realized_definition.{w}", {r[w]: 1.0, q[w]: -1.0})
            regimes[w] = None
        else:
            c = m.var(f"clipped_deficit.{w}", lower=0.0)
            b = m.var(f"regime.{w}", binary=True)
            regimes[w] = b
            # Exact graph c=max(d,0); the public bounds supply valid M values.
            m.row(f"clip_above_deficit.{w}", {c: 1.0, d[w]: -1.0}, lower=0.0)
            m.row(f"clip_positive_branch.{w}", {c: 1.0, b: -max(0.0, hi)}, upper=0.0)
            m.row(f"clip_negative_branch.{w}", {c: 1.0, d[w]: -1.0,
                  b: max(0.0, -lo)}, upper=max(0.0, -lo))
            m.eq(f"realized_definition.{w}", {r[w]: 1.0, q[w]: -1.0, c: 1.0})
    m.eq("realized_total", {R: 1.0, **{r[w]: -1.0 for w in wells}})
    m.eq("Z_normalization", {Z: 20.0, R: -1.0}, -600.0)
    Z2 = m.pwl("Z2", Z, pw["Z2"]["nodes"], pw["Z2"]["values"])
    fc = data["layer2"]["FOPT"]["coefficients"]
    fterms = {FOPT: 1.0, Z2: -fc["Z2"]}
    for j, w in enumerate(wells, 1):
        fterms[r[w]] = -fc[f"r{j}"]/20.0
    m.eq("FOPT_definition", fterms, fc["intercept"]-
         sum(fc[f"r{j}"]*80.0/20.0 for j in range(1, len(wells)+1)))
    wc = data["layer2"]["FWIT"]["coefficients"]
    m.eq("FWIT_definition", {FWIT: 1.0, Z: -wc["Z"]}, wc["intercept"])
    m.row("epsilon_FWIT", {FWIT: 1.0}, upper=epsilon)
    return m, q, r, regimes, FOPT, FWIT, R


def evaluate(data, requested):
    def interp(key, x):
        nodes = data["pwl_functions"][key]["nodes"]
        vals = data["pwl_functions"][key]["values"]
        if not nodes[0]-1e-7 <= x <= nodes[-1]+1e-7:
            raise ValueError(f"{key} outside interpolation domain: {x}")
        j = min(max(int(np.searchsorted(nodes, x, side="right"))-1, 0), len(nodes)-2)
        return vals[j] + (x-nodes[j])*(vals[j+1]-vals[j])/(nodes[j+1]-nodes[j])
    Q = (sum(requested.values())-600.0)/20.0
    realized = {}
    for w, qv in requested.items():
        own = (qv-80.0)/20.0
        p = data["layer1_deficit_models"][w]
        deficit = p.get("intercept", 0.0)+p.get("Q", 0.0)*Q+p.get("own", 0.0)*own
        deficit += p.get("Q2", 0.0)*interp("Q2", Q)
        if "own2" in p:
            deficit += p["own2"]*interp("own2_INJECT3", own)
        realized[w] = qv-min(max(deficit, 0.0), qv)
    R = sum(realized.values())
    Z = (R-600.0)/20.0
    fc = data["layer2"]["FOPT"]["coefficients"]
    FOPT = fc["intercept"] + sum(fc[f"r{j}"]*(realized[w]-80.0)/20.0
                                  for j, w in enumerate(data["wells"], 1))
    FOPT += fc["Z2"]*interp("Z2", Z)
    wc = data["layer2"]["FWIT"]["coefficients"]
    FWIT = wc["intercept"]+wc["Z"]*Z
    return realized, R, FOPT, FWIT


def solve(epsilon):
    if not math.isfinite(epsilon):
        raise ValueError("epsilon must be finite")
    data = json.loads(DATA.read_text())
    m, q, r, regimes, FOPT, FWIT, R = build(data, epsilon)
    bounds, constraints = m.matrices()
    objective = np.zeros(len(m.names))
    objective[FOPT] = -1.0
    result = milp(objective, integrality=np.array(m.integrality, dtype=np.int32),
                  bounds=bounds, constraints=constraints,
                  options={"mip_rel_gap": 1e-9})
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(result.status, "error")
    output = {"status": status, "epsilon_FWIT": epsilon,
              "requested": None, "realized": None, "R": None,
              "FOPT": None, "FWIT": None, "solver_gap": None,
              "regimes": None}
    if result.x is not None:
        x = result.x
        output.update(requested={w: float(x[q[w]]) for w in data["wells"]},
                      realized={w: float(x[r[w]]) for w in data["wells"]},
                      R=float(x[R]), FOPT=float(x[FOPT]), FWIT=float(x[FWIT]),
                      solver_gap=float(result.mip_gap) if result.mip_gap is not None else None,
                      regimes={w: (int(round(x[regimes[w]])) if regimes[w] is not None else 0)
                               for w in data["wells"]})
        evr, evR, evF, evW = evaluate(data, output["requested"])
        output["verification"] = {
            "max_realized_abs_error": max(abs(evr[w]-output["realized"][w]) for w in data["wells"]),
            "R_abs_error": abs(evR-output["R"]),
            "FOPT_abs_error": abs(evF-output["FOPT"]),
            "FWIT_abs_error": abs(evW-output["FWIT"]),
            "capacity_excess": max(0.0, sum(output["requested"].values())-data["decision_variables"]["capacity_requested"]),
            "epsilon_excess": max(0.0, evW-epsilon)
        }
        if max(output["verification"].values()) > 1e-4:
            output["status"] = "error"
            output["error"] = "Independent evaluation disagrees with the MILP solution"
    return output, m


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    try:
        output, _ = solve(args.epsilon)
    except Exception as exc:
        output = {"status": "error", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "regimes": None, "error": f"{type(exc).__name__}: {exc}"}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")
    if output["status"] != "optimal":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
