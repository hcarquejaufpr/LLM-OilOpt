#!/usr/bin/env python3
"""Exact MILP for the public P2 problem (SciPy/HiGHS)."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer = [], [], [], []
        self.rows = []

    def var(self, name, lower=-math.inf, upper=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lower)
        self.ub.append(1 if binary else upper)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, name, terms, lower=-math.inf, upper=math.inf):
        coeff = {}
        for i, value in terms:
            coeff[i] = coeff.get(i, 0.0) + value
        self.rows.append((name, coeff, lower, upper))

    def eq(self, name, terms, rhs):
        self.row(name, terms, rhs, rhs)

    def le(self, name, terms, rhs):
        self.row(name, terms, upper=rhs)

    def matrices(self):
        ri, ci, data = [], [], []
        for k, (_, coeff, _, _) in enumerate(self.rows):
            for i, value in coeff.items():
                if value:
                    ri.append(k); ci.append(i); data.append(value)
        a = coo_matrix((data, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        constraints = LinearConstraint(a, [r[2] for r in self.rows], [r[3] for r in self.rows])
        return constraints, Bounds(self.lb, self.ub)

    def export(self, objective, epsilon):
        return {
            "schema": "p2-exact-milp-v1", "source": "shared/problema_p2_public.json",
            "objective": {"sense": "min", "coefficients": {self.names[i]: v for i, v in enumerate(objective) if v}},
            "parameter": {"name": "epsilon_FWIT", "value": epsilon},
            "variables": [{"name": n, "lower": self.lb[i], "upper": self.ub[i],
                           "type": "binary" if self.integer[i] else "continuous"}
                          for i, n in enumerate(self.names)],
            "constraints": [{"name": n, "coefficients": {self.names[i]: v for i, v in coeff.items() if v},
                             "lower": lo, "upper": hi}
                            for n, coeff, lo, hi in self.rows],
            "notes": "Infinity bounds are serialized as null; epsilon row is instantiated for the recorded value."
        }


def pwl(model, label, x, points):
    """Multiple-choice disaggregated segment graph; exact at knots and interiors."""
    xs, ys = points["nodes"], points["values"]
    y = model.var(label + ".value")
    active = [model.var(f"{label}.segment.{j}", binary=True) for j in range(len(xs)-1)]
    offset = [model.var(f"{label}.fraction.{j}", 0, 1) for j in range(len(xs)-1)]
    model.eq(label + ".one_segment", [(b, 1) for b in active], 1)
    for j, (t, b) in enumerate(zip(offset, active)):
        model.le(f"{label}.fraction_active.{j}", [(t, 1), (b, -1)], 0)
    model.eq(label + ".argument", [(x, 1)] +
             [(b, -xs[j]) for j, b in enumerate(active)] +
             [(t, -(xs[j+1]-xs[j])) for j, t in enumerate(offset)], 0)
    model.eq(label + ".ordinate", [(y, 1)] +
             [(b, -ys[j]) for j, b in enumerate(active)] +
             [(t, -(ys[j+1]-ys[j])) for j, t in enumerate(offset)], 0)
    return y


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    fixed = p["decision_variables"]["fixed"]
    domains = p["decision_variables"]["domains"]
    q = {w: m.var("q."+w, *(fixed[w], fixed[w]) if w in fixed else domains[w]) for w in wells}
    r = {w: m.var("r."+w) for w in wells}
    m.le("requested_capacity", [(q[w], 1) for w in wells], p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq("Q_definition", [(Q, 20)] + [(q[w], -1) for w in wells], -600)
    own3 = m.var("own.INJECT3")
    m.eq("own3_definition", [(own3, 20), (q["INJECT3"], -1)], -80)
    own2 = pwl(m, "PWL.own2_INJECT3", own3, p["pwl_functions"]["own2_INJECT3"])
    Q2 = pwl(m, "PWL.Q2", Q, p["pwl_functions"]["Q2"])

    for w in wells:
        co = p["layer1_deficit_models"][w]
        if not co:
            m.eq("realized."+w, [(r[w], 1), (q[w], -1)], 0)
            continue
        d = m.var("deficit."+w)
        # d = intercept + own*(q-80)/20 + Q*Q + PWL terms.
        terms = [(d, 1), (q[w], -co.get("own", 0)/20), (Q, -co.get("Q", 0))]
        if w == "INJECT3":
            terms += [(own2, -co["own2"]), (Q2, -co["Q2"])]
        m.eq("deficit_definition."+w, terms, co.get("intercept", 0)-4*co.get("own", 0))
        L, U = p["deficit_bounds"][w]
        qlo = fixed[w] if w in fixed else domains[w][0]
        if not (L <= 0 < U < qlo):
            raise ValueError("Public deficit bounds do not certify clipping for " + w)
        # Since d <= U < q_min, clip(d,0,q) = max(d,0).
        c = m.var("clipped."+w)
        b = m.var("positive_deficit."+w, binary=True)
        m.row("clip_lower_d."+w, [(c, 1), (d, -1)], lower=0)
        m.row("clip_lower_zero."+w, [(c, 1)], lower=0)
        m.le("clip_upper_d."+w, [(c, 1), (d, -1), (b, -L)], -L)
        m.le("clip_upper_zero."+w, [(c, 1), (b, -U)], 0)
        m.eq("realized."+w, [(r[w], 1), (q[w], -1), (c, 1)], 0)

    regime = {}
    if "experimental_extension" in p:
        ext = p["experimental_extension"]
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            y = m.var("regime."+w, binary=True)
            regime[w] = y
            lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
            # y=0 implies q<=T; y=1 implies q>=T.
            m.le("regime_upper."+w, [(q[w], 1), (y, -(hi-threshold))], threshold)
            m.le("regime_lower."+w, [(q[w], -1), (y, threshold-lo)], -lo)
        m.le("regime_cardinality", [(y, 1) for y in regime.values()], ext["max_high_regimes"])
        m.le("regime_group_capacity", [(q[w], 1) for w in ext["wells"]], ext["group_capacity"])

    Z = m.var("Z")
    m.eq("Z_definition", [(Z, 20)] + [(r[w], -1) for w in wells], -600)
    Z2 = pwl(m, "PWL.Z2", Z, p["pwl_functions"]["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    m.le("FWIT_epsilon", [(Z, fw["Z"])], epsilon-fw["intercept"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    objective = np.zeros(len(m.names))
    for i, w in enumerate(wells, 1):
        objective[r[w]] = -fc[f"r{i}"]/20/1000
    objective[Z2] = -fc["Z2"]/1000
    return m, objective, q, r, regime


def interpolate(x, points):
    xs, ys = points["nodes"], points["values"]
    if x < xs[0]-1e-7 or x > xs[-1]+1e-7:
        raise ValueError("Solution falls outside PWL graph")
    for j in range(len(xs)-1):
        if x <= xs[j+1]+1e-12:
            t = min(1.0, max(0.0, (x-xs[j])/(xs[j+1]-xs[j])))
            return ys[j]+t*(ys[j+1]-ys[j])
    return ys[-1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epsilon", type=float, required=True)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--model-out", type=Path)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    m, objective, qidx, ridx, regime_idx = build(p, args.epsilon)
    if args.model_out:
        # Export a portable algebraic model, with null standing for unbounded sides.
        payload = m.export(objective, args.epsilon)
        for v in payload["variables"]:
            for key in ("lower", "upper"):
                if not math.isfinite(v[key]): v[key] = None
        for row in payload["constraints"]:
            for key in ("lower", "upper"):
                if not math.isfinite(row[key]): row[key] = None
        args.model_out.write_text(json.dumps(payload, indent=2, allow_nan=False)+"\n")
    constraints, bounds = m.matrices()
    res = milp(objective, integrality=m.integer, bounds=bounds,
               constraints=constraints, options={"mip_rel_gap": 1e-9})
    if res.status == 2:
        out = {"status": "infeasible", "epsilon_FWIT": args.epsilon,
               "requested": None, "realized": None, "R": None,
               "FOPT": None, "FWIT": None, "solver_gap": None}
        args.output.write_text(json.dumps(out, indent=2)+"\n")
        return
    if res.x is None or res.status != 0:
        raise RuntimeError(f"MILP failed: {res.message}; status={res.status}")
    q = {w: float(res.x[i]) for w, i in qidx.items()}
    r = {w: float(res.x[i]) for w, i in ridx.items()}
    R = sum(r.values())
    Z = (R-600)/20
    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = fc["intercept"] + sum(fc[f"r{i}"]*(r[w]-80)/20 for i, w in enumerate(p["wells"], 1))
    FOPT += fc["Z2"]*interpolate(Z, p["pwl_functions"]["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    FWIT = fw["intercept"]+fw["Z"]*Z
    out = {"status": "optimal", "epsilon_FWIT": args.epsilon,
           "requested": q, "realized": r, "R": R, "FOPT": FOPT,
           "FWIT": FWIT, "solver_gap": float(res.mip_gap)}
    if regime_idx:
        out["regimes"] = {w: int(round(res.x[i])) for w, i in regime_idx.items()}
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
