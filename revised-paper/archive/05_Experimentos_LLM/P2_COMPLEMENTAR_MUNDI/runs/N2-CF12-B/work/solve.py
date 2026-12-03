#!/usr/bin/env python3
"""Exact MILP for the public P2 model. Requires SciPy with scipy.optimize.milp."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class LinearModel:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.row_lower, self.row_upper, self.labels = [], [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, label, terms, lo=-np.inf, hi=np.inf):
        terms = {i: float(v) for i, v in terms.items() if v != 0}
        self.labels.append(label)
        self.rows.append(terms)
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def eq(self, label, terms, rhs):
        self.row(label, terms, rhs, rhs)

    def pwl(self, name, x_terms, x_constant, nodes, values):
        """Disaggregated segment graph: exactly one segment and its local fraction."""
        v = self.var(name + "_value", min(values), max(values))
        bs, ts = [], []
        for j in range(len(nodes) - 1):
            b = self.var(f"{name}_segment_{j}", binary=True)
            t = self.var(f"{name}_fraction_{j}", 0, 1)
            bs.append(b)
            ts.append(t)
            self.row(f"{name}_fraction_active_{j}", {t: 1, b: -1}, hi=0)
        self.eq(name + "_one_segment", {b: 1 for b in bs}, 1)
        tx = dict(x_terms)
        for j, (b, t) in enumerate(zip(bs, ts)):
            tx[b] = tx.get(b, 0) - nodes[j]
            tx[t] = tx.get(t, 0) - (nodes[j + 1] - nodes[j])
        self.eq(name + "_argument", tx, -x_constant)
        ty = {v: 1}
        for j, (b, t) in enumerate(zip(bs, ts)):
            ty[b] = -values[j]
            ty[t] = -(values[j + 1] - values[j])
        self.eq(name + "_ordinate", ty, 0)
        return v

    def matrices(self):
        ri, ci, data = [], [], []
        for k, row in enumerate(self.rows):
            for i, value in row.items():
                ri.append(k)
                ci.append(i)
                data.append(value)
        a = coo_matrix((data, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        return Bounds(self.lower, self.upper), LinearConstraint(a, self.row_lower, self.row_upper)

    def export(self, source):
        return {
            "schema": "p2-exact-milp-v1",
            "source": str(source.relative_to(ROOT)),
            "objective": "maximize FOPT (solver minimizes negative FOPT/1000)",
            "epsilon_parameter": "FWIT <= epsilon_FWIT",
            "variables": [
                {"name": n, "lower": None if not math.isfinite(l) else l,
                 "upper": None if not math.isfinite(u) else u, "binary": bool(z)}
                for n, l, u, z in zip(self.names, self.lower, self.upper, self.integer)
            ],
            "constraints": [
                {"name": label, "terms": {self.names[i]: v for i, v in row.items()},
                 "lower": None if not math.isfinite(lo) else lo,
                 "upper": None if not math.isfinite(hi) else hi}
                for label, row, lo, hi in zip(self.labels, self.rows, self.row_lower, self.row_upper)
            ],
        }


def build(public, epsilon):
    m = LinearModel()
    wells = public["wells"]
    dv = public["decision_variables"]
    q, r = {}, {}
    for w in wells:
        lo, hi = (dv["fixed"][w],) * 2 if w in dv["fixed"] else dv["domains"][w]
        q[w] = m.var("q_" + w, lo, hi)
    m.row("requested_capacity", {q[w]: 1 for w in wells}, hi=dv["capacity_requested"])
    Q = m.var("Q")
    m.eq("Q_definition", {Q: 20, **{q[w]: -1 for w in wells}}, -600)

    f = public["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", {q["INJECT3"]: 1 / 20}, -4,
                 f["own2_INJECT3"]["nodes"], f["own2_INJECT3"]["values"])
    q2 = m.pwl("Q2", {Q: 1}, 0, f["Q2"]["nodes"], f["Q2"]["values"])

    for w in wells:
        dmod = public["layer1_deficit_models"][w]
        r[w] = m.var("r_" + w, 0, dv["fixed"].get(w, dv["domains"].get(w, [0, 0])[-1]))
        if not dmod:
            m.eq("realized_" + w, {r[w]: 1, q[w]: -1}, 0)
            continue
        d = m.var("deficit_" + w)
        c = m.var("clipped_" + w, 0)
        terms = {d: 1, q[w]: -dmod.get("own", 0) / 20, Q: -dmod.get("Q", 0)}
        if w == "INJECT3":
            terms[own2] = -dmod["own2"]
            terms[q2] = -dmod["Q2"]
        m.eq("deficit_definition_" + w, terms,
             dmod.get("intercept", 0) - 4 * dmod.get("own", 0))
        L, U = public["deficit_bounds"][w]
        b = m.var("deficit_positive_" + w, binary=True)
        m.row("clip_lower_deficit_" + w, {d: 1, c: -1}, hi=0)
        m.row("clip_upper_zero_" + w, {c: 1, b: -U}, hi=0)
        m.row("clip_upper_deficit_" + w, {c: 1, d: -1, b: -L}, hi=-L)
        m.eq("realized_" + w, {r[w]: 1, q[w]: -1, c: 1}, 0)

    Z = m.var("Z")
    m.eq("Z_definition", {Z: 20, **{r[w]: -1 for w in wells}}, -600)
    z2 = m.pwl("Z2", {Z: 1}, 0, f["Z2"]["nodes"], f["Z2"]["values"])
    fc = public["layer2"]["FOPT"]["coefficients"]
    fopt = m.var("FOPT")
    m.eq("FOPT_definition", {fopt: 1, z2: -fc["Z2"],
          **{r[w]: -fc[f"r{i}"] / 20 for i, w in enumerate(wells, 1)}},
          fc["intercept"] - 4 * sum(fc[f"r{i}"] for i in range(1, 9)))
    fw = public["layer2"]["FWIT"]["coefficients"]
    fwit = m.var("FWIT")
    m.eq("FWIT_definition", {fwit: 1, Z: -fw["Z"]}, fw["intercept"])
    m.row("epsilon_FWIT", {Z: 1}, hi=(epsilon - fw["intercept"]) / fw["Z"])

    regimes = {}
    if "experimental_extension" in public:
        e = public["experimental_extension"]
        for w in e["wells"]:
            y = m.var("regime_" + w, binary=True)
            regimes[w] = y
            lo, hi = dv["domains"][w]
            threshold = e["regime_threshold"]
            m.row("regime_low_" + w, {q[w]: 1, y: -(hi - threshold)}, hi=threshold)
            m.row("regime_high_" + w, {q[w]: 1, y: -(threshold - lo)}, lo=lo)
        m.row("regime_cardinality", {y: 1 for y in regimes.values()}, hi=e["max_high_regimes"])
        m.row("regime_group_capacity", {q[w]: 1 for w in e["wells"]}, hi=e["group_capacity"])
    return m, q, r, fopt, fwit, regimes


def solve(epsilon, output):
    public = json.loads(PUBLIC.read_text())
    m, q, r, fopt, fwit, regimes = build(public, epsilon)
    bounds, constraints = m.matrices()
    objective = np.zeros(len(m.names))
    objective[fopt] = -0.001
    result = milp(objective, integrality=m.integer, bounds=bounds,
                  constraints=constraints, options={"mip_rel_gap": 1e-9})
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded"}.get(result.status, "error")
    record = {"status": status, "epsilon_FWIT": epsilon, "requested": None,
              "realized": None, "R": None, "FOPT": None, "FWIT": None,
              "solver_gap": None if result.mip_gap is None else float(result.mip_gap)}
    if result.x is not None:
        record.update(requested={w: float(result.x[i]) for w, i in q.items()},
                      realized={w: float(result.x[i]) for w, i in r.items()},
                      R=float(sum(result.x[i] for i in r.values())),
                      FOPT=float(result.x[fopt]), FWIT=float(result.x[fwit]))
        if regimes:
            record["regimes"] = {w: int(round(result.x[i])) for w, i in regimes.items()}
    elif regimes:
        record["regimes"] = None
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    return status, m


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    solve(args.epsilon, args.output)


if __name__ == "__main__":
    main()
