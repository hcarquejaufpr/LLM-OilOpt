#!/usr/bin/env python3
"""Exact MILP for the public P2 instance. Requires scipy and numpy."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "shared/problema_p2_public.json").read_text())
WELLS = DATA["wells"]


class Model:
    def __init__(self):
        self.names = []
        self.lower = []
        self.upper = []
        self.integer = []
        self.rows = []
        self.row_lb = []
        self.row_ub = []
        self.row_names = []

    def var(self, name, lb=-math.inf, ub=math.inf, integer=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(float(lb))
        self.upper.append(float(ub))
        self.integer.append(int(integer))
        return i

    def row(self, name, coeff, lb=-math.inf, ub=math.inf):
        self.row_names.append(name)
        self.rows.append({int(k): float(v) for k, v in coeff.items() if v})
        self.row_lb.append(float(lb))
        self.row_ub.append(float(ub))

    def eq(self, name, coeff, rhs):
        self.row(name, coeff, rhs, rhs)

    def pwl(self, name, x, nodes, values):
        """Exact union of closed line segments, including both endpoint choices."""
        y = self.var(name + ".value", min(values), max(values))
        segments = [self.var(f"{name}.segment[{k}]", 0, 1, True)
                    for k in range(len(nodes) - 1)]
        fractions = [self.var(f"{name}.fraction[{k}]", 0, 1)
                     for k in range(len(nodes) - 1)]
        self.eq(name + ".one_segment", {s: 1 for s in segments}, 1)
        for k, (s, t) in enumerate(zip(segments, fractions)):
            self.row(f"{name}.fraction_active[{k}]", {t: 1, s: -1}, ub=0)
        xc = {x: 1}
        yc = {y: 1}
        for k, (s, t) in enumerate(zip(segments, fractions)):
            xc[s] = -nodes[k]
            xc[t] = -(nodes[k + 1] - nodes[k])
            yc[s] = -values[k]
            yc[t] = -(values[k + 1] - values[k])
        self.eq(name + ".argument", xc, 0)
        self.eq(name + ".interpolation", yc, 0)
        return y

    def arrays(self):
        rr, cc, vv = [], [], []
        for j, row in enumerate(self.rows):
            for i, value in row.items():
                rr.append(j)
                cc.append(i)
                vv.append(value)
        mat = coo_array((np.array(vv, dtype=float),
                         (np.array(rr, dtype=np.int32), np.array(cc, dtype=np.int32))),
                        shape=(len(self.rows), len(self.names))).tocsr()
        return Bounds(self.lower, self.upper), LinearConstraint(
            mat, self.row_lb, self.row_ub)


def build(epsilon, experimental=False):
    m = Model()
    dom = DATA["decision_variables"]["domains"]
    q = {}
    for w in WELLS:
        lo, hi = ([DATA["decision_variables"]["fixed"][w]] * 2
                  if w in DATA["decision_variables"]["fixed"] else dom[w])
        q[w] = m.var("q." + w, lo, hi)
    m.row("capacity_requested", {v: 1 for v in q.values()},
          ub=DATA["decision_variables"]["capacity_requested"])

    Q = m.var("Q", DATA["pwl_functions"]["Q2"]["nodes"][0],
              DATA["pwl_functions"]["Q2"]["nodes"][-1])
    m.eq("Q_definition", {Q: 20, **{v: -1 for v in q.values()}}, -600)
    Q2 = m.pwl("Q2", Q, **{k: DATA["pwl_functions"]["Q2"][k]
                             for k in ("nodes", "values")})

    own3 = m.var("own.INJECT3")
    m.eq("own3_definition", {own3: 20, q["INJECT3"]: -1}, -80)
    own2 = m.pwl("own2_INJECT3", own3,
                 **{k: DATA["pwl_functions"]["own2_INJECT3"][k]
                    for k in ("nodes", "values")})

    d, clipped, r, sign = {}, {}, {}, {}
    for w in WELLS:
        terms = DATA["layer1_deficit_models"][w]
        L, U = DATA["deficit_bounds"][w]
        d[w] = m.var("deficit." + w)
        dc = {d[w]: 1}
        intercept = terms.get("intercept", 0)
        if "Q" in terms:
            dc[Q] = -terms["Q"]
        if "Q2" in terms:
            dc[Q2] = -terms["Q2"]
        if "own" in terms:
            dc[q[w]] = -terms["own"] / 20
            intercept -= terms["own"] * 80 / 20
        if "own2" in terms:
            dc[own2] = -terms["own2"]
        m.eq("deficit_definition." + w, dc, intercept)
        if not terms:
            clipped[w] = m.var("clipped." + w, 0, 0)
        else:
            # U < min(q) on each affected well, so clip(d,0,q)=max(d,0).
            assert U < (DATA["decision_variables"]["fixed"].get(w, dom.get(w, [None])[0]))
            clipped[w] = m.var("clipped." + w, 0, max(0, U))
            sign[w] = m.var("positive_deficit." + w, 0, 1, True)
            c, b = clipped[w], sign[w]
            m.row("clip_lower_d." + w, {c: 1, d[w]: -1}, lb=0)
            # c <= d - L(1-b)
            m.row("clip_upper_d." + w, {c: 1, d[w]: -1, b: -L}, ub=-L)
            m.row("clip_upper_zero." + w, {c: 1, b: -U}, ub=0)
        r[w] = m.var("r." + w)
        m.eq("realized_definition." + w,
             {r[w]: 1, q[w]: -1, clipped[w]: 1}, 0)

    Z = m.var("Z", DATA["pwl_functions"]["Z2"]["nodes"][0],
              DATA["pwl_functions"]["Z2"]["nodes"][-1])
    m.eq("Z_definition", {Z: 20, **{v: -1 for v in r.values()}}, -600)
    Z2 = m.pwl("Z2", Z, **{k: DATA["pwl_functions"]["Z2"][k]
                             for k in ("nodes", "values")})
    fcoef = DATA["layer2"]["FOPT"]["coefficients"]
    fopt = m.var("FOPT")
    fc = {fopt: 1, Z2: -fcoef["Z2"]}
    for i, w in enumerate(WELLS, 1):
        fc[r[w]] = -fcoef[f"r{i}"] / 20
    fconstant = fcoef["intercept"] - sum(fcoef[f"r{i}"] * 80 / 20
                                         for i in range(1, 9))
    m.eq("FOPT_definition", fc, fconstant)
    wcoef = DATA["layer2"]["FWIT"]["coefficients"]
    fwit = m.var("FWIT")
    m.eq("FWIT_definition", {fwit: 1, Z: -wcoef["Z"]}, wcoef["intercept"])
    m.row("epsilon_FWIT", {fwit: 1}, ub=epsilon)

    regimes = {}
    if experimental:
        ex = DATA["experimental_extension"]
        for w in ex["wells"]:
            lo, hi = dom[w]
            y = m.var("regime." + w, 0, 1, True)
            regimes[w] = y
            T = ex["regime_threshold"]
            m.row("regime_upper." + w, {q[w]: 1, y: -(hi - T)}, ub=T)
            m.row("regime_lower." + w, {q[w]: 1, y: -(T - lo)}, lb=lo)
        m.row("group_capacity", {q[w]: 1 for w in ex["wells"]},
              ub=ex["group_capacity"])
        m.row("max_high_regimes", {v: 1 for v in regimes.values()},
              ub=ex["max_high_regimes"])
    return m, q, r, regimes, fopt, fwit


def solve(epsilon, experimental=False, time_limit=None):
    if not math.isfinite(epsilon):
        raise ValueError("epsilon must be finite")
    m, q, r, regimes, fopt, fwit = build(epsilon, experimental)
    bounds, constraints = m.arrays()
    obj = np.zeros(len(m.names))
    obj[fopt] = -1
    options = {"mip_rel_gap": 1e-9}
    if time_limit is not None:
        options["time_limit"] = time_limit
    result = milp(obj, integrality=np.array(m.integer, dtype=np.int32),
                  bounds=bounds, constraints=constraints, options=options)
    status = {0: "optimal", 1: "limit", 2: "infeasible",
              3: "unbounded", 4: "error"}.get(result.status, "error")
    output = {"status": status, "epsilon_FWIT": epsilon,
              "requested": None, "realized": None, "R": None,
              "FOPT": None, "FWIT": None, "solver_gap": None}
    if result.x is not None:
        x = result.x
        output.update(requested={w: float(x[q[w]]) for w in WELLS},
                      realized={w: float(x[r[w]]) for w in WELLS},
                      R=float(sum(x[r[w]] for w in WELLS)),
                      FOPT=float(x[fopt]), FWIT=float(x[fwit]),
                      solver_gap=float(result.mip_gap) if result.mip_gap is not None else None)
        if experimental:
            output["regimes"] = {w: int(round(x[v])) for w, v in regimes.items()}
    elif experimental:
        output["regimes"] = None
    return output, m, result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--experimental", action="store_true")
    parser.add_argument("--time-limit", type=float)
    args = parser.parse_args()
    try:
        outcome, _, _ = solve(args.epsilon, args.experimental, args.time_limit)
    except Exception as exc:
        outcome = {"status": "error", "epsilon_FWIT": args.epsilon if math.isfinite(args.epsilon) else None,
                   "requested": None, "realized": None, "R": None,
                   "FOPT": None, "FWIT": None, "solver_gap": None,
                   "error": str(exc)}
        if args.experimental:
            outcome["regimes"] = None
    args.output.write_text(json.dumps(outcome, indent=2, allow_nan=False) + "\n")
    print(json.dumps(outcome, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
