#!/usr/bin/env python3
"""Solve the public P2 v3 model as a mixed-integer linear program."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer = [], [], [], []
        self.rows, self.lo, self.hi = [], [], []

    def var(self, name, lb=-math.inf, ub=math.inf, binary=False):
        idx = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lb)
        self.ub.append(1 if binary else ub)
        self.integer.append(1 if binary else 0)
        return idx

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append(terms)
        self.lo.append(lo)
        self.hi.append(hi)

    def eq(self, terms, rhs=0):
        self.row(terms, rhs, rhs)

    def le(self, terms, rhs):
        self.row(terms, hi=rhs)

    def ge(self, terms, rhs):
        self.row(terms, lo=rhs)

    def pwl(self, label, x, nodes, values):
        """Exact non-extrapolating graph via one selected segment."""
        assert len(nodes) == len(values) and len(nodes) >= 2
        assert all(a < b for a, b in zip(nodes, nodes[1:]))
        v = self.var(label)
        segments = []
        xeq, veq = {x: 1}, {v: 1}
        for k in range(len(nodes) - 1):
            z = self.var(f"{label}.segment[{k}]", binary=True)
            t = self.var(f"{label}.fraction[{k}]", lb=0, ub=1)
            segments.append(z)
            self.le({t: 1, z: -1}, 0)
            xeq[z], xeq[t] = -nodes[k], -(nodes[k + 1] - nodes[k])
            veq[z], veq[t] = -values[k], -(values[k + 1] - values[k])
        self.eq({z: 1 for z in segments}, 1)
        self.eq(xeq)
        self.eq(veq)
        return v

    def solve(self, objective):
        ri, ci, vals = [], [], []
        for k, row in enumerate(self.rows):
            for j, a in row.items():
                if a:
                    ri.append(k); ci.append(j); vals.append(a)
        A = coo_matrix((vals, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names)); c[objective] = -1
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(A, self.lo, self.hi),
                    options={"mip_rel_gap": 1e-9})


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    domains = {**{w: [v, v] for w, v in data["decision_variables"]["fixed"].items()},
               **data["decision_variables"]["domains"]}
    q = {w: m.var(f"q.{w}", *domains[w]) for w in wells}
    m.le({j: 1 for j in q.values()}, data["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    m.eq({Q: 20, **{j: -1 for j in q.values()}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    functions = data["pwl_functions"]
    own2 = m.pwl("PWL.own2_INJECT3", own3, **{k: functions["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = m.pwl("PWL.Q2", Q, **{k: functions["Q2"][k] for k in ("nodes", "values")})

    r, deficits, clips, clip_binary = {}, {}, {}, {}
    for w in wells:
        r[w] = m.var(f"r.{w}")
        spec = data["layer1_deficit_models"][w]
        if not spec:
            m.eq({r[w]: 1, q[w]: -1})
            continue
        d = deficits[w] = m.var(f"deficit.{w}")
        terms = {d: 1, q[w]: -spec.get("own", 0)/20,
                 Q: -spec.get("Q", 0)}
        constant = spec.get("intercept", 0) - spec.get("own", 0)*4
        if "own2" in spec:
            terms[own2] = -spec["own2"]
        if "Q2" in spec:
            terms[Q2] = -spec["Q2"]
        m.eq(terms, constant)
        L, U = data["deficit_bounds"][w]
        if not (L < 0 < U and U < domains[w][0]):
            raise ValueError(f"invalid clipping Big-M bounds for {w}")
        c = clips[w] = m.var(f"clip.{w}", lb=0)
        b = clip_binary[w] = m.var(f"clip_positive.{w}", binary=True)
        # c = max(d,0). U < min(q) proves min(c,q) = c.
        m.ge({c: 1, d: -1}, 0)
        m.le({c: 1, b: -U}, 0)
        m.le({c: 1, d: -1, b: -L}, -L)
        m.eq({r[w]: 1, q[w]: -1, c: 1})

    R = m.var("R")
    m.eq({R: 1, **{j: -1 for j in r.values()}})
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl("PWL.Z2", Z, **{k: functions["Z2"][k] for k in ("nodes", "values")})

    f = m.var("FOPT")
    fc = data["layer2"]["FOPT"]["coefficients"]
    fterms = {f: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        fterms[r[w]] = -fc[f"r{i}"]/20
    m.eq(fterms, fc["intercept"] - 4*sum(fc[f"r{i}"] for i in range(1, 9)))
    fw = m.var("FWIT")
    wc = data["layer2"]["FWIT"]["coefficients"]
    m.eq({fw: 1, Z: -wc["Z"]}, wc["intercept"])
    m.le({fw: 1}, epsilon)

    ext = data["experimental_extension"]
    regimes = {}
    threshold = ext["regime_threshold"]
    for w in ext["wells"]:
        lo, hi = domains[w]
        y = regimes[w] = m.var(f"regime.{w}", binary=True)
        m.le({q[w]: 1, y: -(hi-threshold)}, threshold)
        m.ge({q[w]: 1, y: -(threshold-lo)}, lo)
    m.le({regimes[w]: 1 for w in ext["wells"]}, ext["max_high_regimes"])
    m.le({q[w]: 1 for w in ext["wells"]}, ext["group_capacity"])
    return m, q, r, R, f, fw, regimes


def run(epsilon):
    data = json.loads(DATA.read_text())
    result = dict(status="error", epsilon_FWIT=epsilon if math.isfinite(epsilon) else None,
                  requested=None, realized=None,
                  R=None, FOPT=None, FWIT=None, solver_gap=None, regimes=None)
    if not math.isfinite(epsilon):
        result["error"] = "epsilon must be finite"
        return result
    try:
        m, q, r, R, f, fw, regimes = build(data, epsilon)
        sol = m.solve(f)
        result["status"] = {0: "optimal", 1: "limit", 2: "infeasible",
                             3: "unbounded", 4: "solver_error"}.get(sol.status, "solver_error")
        if sol.x is not None:
            x = sol.x
            result.update(requested={w: float(x[j]) for w, j in q.items()},
                          realized={w: float(x[j]) for w, j in r.items()},
                          R=float(x[R]), FOPT=float(x[f]), FWIT=float(x[fw]),
                          solver_gap=float(sol.mip_gap) if sol.mip_gap is not None else None,
                          regimes={w: int(round(x[j])) for w, j in regimes.items()})
        if result["status"] not in ("optimal", "infeasible"):
            result["error"] = sol.message
    except Exception as exc:
        result["status"] = "error"
        result["error"] = f"{type(exc).__name__}: {exc}"
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    try:
        outcome = run(float(args.epsilon))
    except ValueError:
        outcome = dict(status="error", epsilon_FWIT=None, requested=None,
                       realized=None, R=None, FOPT=None, FWIT=None,
                       solver_gap=None, regimes=None,
                       error="epsilon must be a finite number")
    args.output.write_text(json.dumps(outcome, indent=2, allow_nan=False) + "\n")
    return 0 if outcome["status"] == "optimal" else 1


if __name__ == "__main__":
    raise SystemExit(main())
