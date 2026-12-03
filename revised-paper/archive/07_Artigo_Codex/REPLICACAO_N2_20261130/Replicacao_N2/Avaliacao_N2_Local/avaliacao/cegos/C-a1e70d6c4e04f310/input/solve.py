#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 instance (no physical simulator)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.row_lb, self.row_ub, self.row_names = [], [], [], []
        self.objective = {}

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        j = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else float(lo))
        self.ub.append(1.0 if binary else float(hi))
        self.integrality.append(1 if binary else 0)
        return j

    def row(self, name, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({int(k): float(v) for k, v in terms.items() if v != 0})
        self.row_names.append(name)
        self.row_lb.append(float(lo))
        self.row_ub.append(float(hi))

    def eq(self, name, terms, rhs):
        self.row(name, terms, rhs, rhs)

    def le(self, name, terms, rhs):
        self.row(name, terms, hi=rhs)

    def ge(self, name, terms, rhs):
        self.row(name, terms, lo=rhs)

    def pwl(self, key, x, data):
        nodes, values = data["nodes"], data["values"]
        n = len(nodes)
        assert n == len(values) and n >= 2
        lam = [self.var(f"lambda_{key}_{j}", 0, 1) for j in range(n)]
        seg = [self.var(f"segment_{key}_{j}", binary=True) for j in range(n - 1)]
        y = self.var(f"pwl_{key}", min(values), max(values))
        self.eq(f"{key}_one_segment", {j: 1 for j in seg}, 1)
        self.eq(f"{key}_one_weight", {j: 1 for j in lam}, 1)
        self.eq(f"{key}_argument", {x: 1, **{j: -v for j, v in zip(lam, nodes)}}, 0)
        self.eq(f"{key}_value", {y: 1, **{j: -v for j, v in zip(lam, values)}}, 0)
        for k, l in enumerate(lam):
            t = {l: 1}
            if k > 0:
                t[seg[k - 1]] = -1
            if k < n - 1:
                t[seg[k]] = -1
            self.le(f"{key}_adjacency_{k}", t, 0)
        return y

    def arrays(self):
        ri, ci, va = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                ri.append(i); ci.append(j); va.append(v)
        a = coo_matrix((va, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for j, v in self.objective.items():
            c[j] = -v
        return c, a

    def export(self, source_hash, epsilon):
        return {
            "source_sha256": source_hash,
            "epsilon_FWIT": epsilon,
            "sense": "maximize",
            "objective": {self.names[j]: v for j, v in self.objective.items()},
            "variables": [
                {"name": n, "lower": None if not math.isfinite(l) else l,
                 "upper": None if not math.isfinite(u) else u,
                 "type": "binary" if b else "continuous"}
                for n, l, u, b in zip(self.names, self.lb, self.ub, self.integrality)
            ],
            "constraints": [
                {"name": name, "coefficients": {self.names[j]: v for j, v in row.items()},
                 "lower": None if not math.isfinite(lo) else lo,
                 "upper": None if not math.isfinite(hi) else hi}
                for name, row, lo, hi in zip(self.row_names, self.rows, self.row_lb, self.row_ub)
            ],
        }


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    domains = data["decision_variables"]["domains"]
    q = {}
    for w in wells:
        if w in data["decision_variables"]["fixed"]:
            fixed = data["decision_variables"]["fixed"][w]
            q[w] = m.var("q_" + w, fixed, fixed)
        else:
            q[w] = m.var("q_" + w, *domains[w])
    m.le("requested_capacity", {j: 1 for j in q.values()}, data["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq("Q_definition", {Q: 20, **{j: -1 for j in q.values()}}, -600)
    own = {}
    for w in ["INJECT3", "INJECT6", "INJECT7", "INJECT8"]:
        own[w] = m.var("own_" + w)
        m.eq("own_definition_" + w, {own[w]: 20, q[w]: -1}, -80)
    own2 = m.pwl("own2_INJECT3", own["INJECT3"], data["pwl_functions"]["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, data["pwl_functions"]["Q2"])
    deficit, r = {}, {}
    for w in wells:
        coef = data["layer1_deficit_models"][w]
        d = m.var("deficit_" + w)
        deficit[w] = d
        terms = {d: 1}
        for key, j in [("Q", Q), ("own", own.get(w)), ("own2", own2 if w == "INJECT3" else None), ("Q2", Q2)]:
            if key in coef:
                terms[j] = -coef[key]
        m.eq("deficit_definition_" + w, terms, coef.get("intercept", 0))
        r[w] = m.var("r_" + w)
        if not coef:
            m.eq("realized_definition_" + w, {r[w]: 1, q[w]: -1}, 0)
        else:
            # Public bounds are used only to select valid M values, never as rows.
            L, U = data["deficit_bounds"][w]
            L -= 1e-7; U += 1e-7
            assert U < (data["decision_variables"]["fixed"].get(w) or domains[w][0])
            clip = m.var("clip_" + w, 0)
            active = m.var("clip_active_" + w, binary=True)
            m.ge("clip_ge_deficit_" + w, {clip: 1, d: -1}, 0)
            m.le("clip_le_positive_M_" + w, {clip: 1, active: -U}, 0)
            m.le("clip_le_deficit_M_" + w, {clip: 1, d: -1, active: -L}, -L)
            m.eq("realized_definition_" + w, {r[w]: 1, q[w]: -1, clip: 1}, 0)
    R = m.var("R")
    m.eq("R_definition", {R: 1, **{j: -1 for j in r.values()}}, 0)
    Z = m.var("Z")
    m.eq("Z_definition", {Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, data["pwl_functions"]["Z2"])
    fopt = m.var("FOPT")
    fwit = m.var("FWIT")
    fcoef = data["layer2"]["FOPT"]["coefficients"]
    fterms = {fopt: 1, Z2: -fcoef["Z2"]}
    for k, w in enumerate(wells, start=1):
        fterms[r[w]] = -fcoef[f"r{k}"] / 20
    m.eq("FOPT_definition", fterms, fcoef["intercept"] - sum(fcoef[f"r{k}"] * 80 / 20 for k in range(1, 9)))
    wcoef = data["layer2"]["FWIT"]["coefficients"]
    m.eq("FWIT_definition", {fwit: 1, Z: -wcoef["Z"]}, wcoef["intercept"])
    m.le("epsilon_FWIT", {fwit: 1}, epsilon)
    ext = data["experimental_extension"]
    regimes = {}
    for w in ext["wells"]:
        y = m.var("regime_" + w, binary=True)
        regimes[w] = y
        lo, hi = domains[w]
        t = ext["regime_threshold"]
        m.le("regime_upper_" + w, {q[w]: 1, y: -(hi - t)}, t)
        m.ge("regime_lower_" + w, {q[w]: 1, y: -(t - lo)}, lo)
    m.le("max_high_regimes", {j: 1 for j in regimes.values()}, ext["max_high_regimes"])
    m.le("group_capacity", {q[w]: 1 for w in ext["wells"]}, ext["group_capacity"])
    m.objective[fopt] = 1
    return m, q, r, R, fopt, fwit, regimes


def direct_pwl(x, spec):
    xs, ys = spec["nodes"], spec["values"]
    for i in range(len(xs) - 1):
        if xs[i] - 1e-7 <= x <= xs[i + 1] + 1e-7:
            t = (x - xs[i]) / (xs[i + 1] - xs[i])
            return ys[i] + t * (ys[i + 1] - ys[i])
    raise ValueError("PWL argument outside public nodes")


def evaluate(data, requested):
    Q = (sum(requested.values()) - 600) / 20
    own2 = direct_pwl((requested["INJECT3"] - 80) / 20, data["pwl_functions"]["own2_INJECT3"])
    Q2 = direct_pwl(Q, data["pwl_functions"]["Q2"])
    realized = {}
    for w, qv in requested.items():
        c = data["layer1_deficit_models"][w]
        own = (qv - 80) / 20
        d = c.get("intercept", 0) + c.get("own", 0)*own + c.get("Q", 0)*Q + c.get("own2", 0)*own2 + c.get("Q2", 0)*Q2
        realized[w] = qv - min(max(d, 0), qv)
    R = sum(realized.values()); Z = (R - 600) / 20
    fc = data["layer2"]["FOPT"]["coefficients"]
    FOPT = fc["intercept"] + sum(fc[f"r{i}"] * (realized[w] - 80)/20 for i,w in enumerate(data["wells"], 1)) + fc["Z2"]*direct_pwl(Z, data["pwl_functions"]["Z2"])
    wc = data["layer2"]["FWIT"]["coefficients"]
    FWIT = wc["intercept"] + wc["Z"]*Z
    return realized, R, FOPT, FWIT


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epsilon", required=True, type=float)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    out = {"status": "error", "epsilon_FWIT": args.epsilon, "requested": None,
           "realized": None, "R": None, "FOPT": None, "FWIT": None,
           "solver_gap": None}
    try:
        if not math.isfinite(args.epsilon):
            raise ValueError("epsilon must be finite")
        import hashlib
        raw = SOURCE.read_bytes()
        data = json.loads(raw)
        m, q, r, R, fopt, fwit, regimes = build(data, args.epsilon)
        c, a = m.arrays()
        (HERE / "model.json").write_text(json.dumps(m.export(hashlib.sha256(raw).hexdigest(), args.epsilon), indent=2) + "\n")
        result = milp(c, integrality=np.array(m.integrality),
                      bounds=Bounds(m.lb, m.ub),
                      constraints=LinearConstraint(a, m.row_lb, m.row_ub),
                      options={"mip_rel_gap": 1e-9})
        out["status"] = "optimal" if result.status == 0 else ("infeasible" if result.status == 2 else "solver_error")
        out["solver_gap"] = float(result.mip_gap) if getattr(result, "mip_gap", None) is not None else None
        if result.x is not None:
            x = result.x
            requested = {w: float(x[j]) for w,j in q.items()}
            realized, total, oil, water = evaluate(data, requested)
            if max(abs(realized[w] - x[j]) for w,j in r.items()) > 1e-4 or abs(oil - x[fopt]) > 1e-3 or abs(water - x[fwit]) > 1e-3:
                raise RuntimeError("independent evaluation differs from MILP solution")
            out.update(requested=requested, realized=realized, R=total, FOPT=oil, FWIT=water,
                       regimes={w: int(round(x[j])) for w,j in regimes.items()})
        if out["status"] == "solver_error":
            out["error"] = result.message
    except Exception as exc:
        out["status"] = "error"
        out["error"] = f"{type(exc).__name__}: {exc}"
    Path(args.output).write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    if out["status"] not in ("optimal", "infeasible"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
