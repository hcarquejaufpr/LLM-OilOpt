#!/usr/bin/env python3
"""Exact MILP for the public P2 instance (linear interpolation, no extrapolation)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class Builder:
    def __init__(self):
        self.names, self.lower, self.upper, self.integral = [], [], [], []
        self.rows, self.row_lo, self.row_hi = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integral.append(int(binary))
        return i

    def row(self, coeffs, lo=-np.inf, hi=np.inf):
        self.rows.append({i: v for i, v in coeffs.items() if v})
        self.row_lo.append(lo)
        self.row_hi.append(hi)

    def eq(self, coeffs, rhs):
        self.row(coeffs, rhs, rhs)

    def pwl(self, label, x, table):
        """Disaggregated segment graph: one binary and local distance per segment."""
        xs, ys = table["nodes"], table["values"]
        y = self.var(label + ":value")
        segments = [(self.var(f"{label}:segment:{j}", binary=True),
                     self.var(f"{label}:distance:{j}", lo=0))
                    for j in range(len(xs) - 1)]
        self.eq({b: 1 for b, _ in segments}, 1)
        xrow, yrow = {x: 1}, {y: 1}
        for j, (b, d) in enumerate(segments):
            width = xs[j + 1] - xs[j]
            self.row({d: 1, b: -width}, hi=0)
            xrow[b] = -xs[j]
            xrow[d] = -1
            yrow[b] = -ys[j]
            yrow[d] = -(ys[j + 1] - ys[j]) / width
        self.eq(xrow, 0)
        self.eq(yrow, 0)
        return y

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for row_id, row in enumerate(self.rows):
            for col, val in row.items():
                rr.append(row_id)
                cc.append(col)
                vv.append(val)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1
        return milp(c, integrality=np.array(self.integral),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(a, self.row_lo, self.row_hi),
                    options={"mip_rel_gap": 1e-9})


def build_and_solve(p, epsilon):
    m = Builder()
    wells = p["wells"]
    domain = p["decision_variables"]
    q = {}
    for w in wells:
        if w in domain["fixed"]:
            v = domain["fixed"][w]
            q[w] = m.var("q:" + w, v, v)
        else:
            lo, hi = domain["domains"][w]
            q[w] = m.var("q:" + w, lo, hi)
    m.row({q[w]: 1 for w in wells}, hi=domain["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own:INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    pwl = p["pwl_functions"]
    own2_3 = m.pwl("own2_INJECT3", own3, pwl["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, pwl["Q2"])

    r = {}
    for w in wells:
        model = p["layer1_deficit_models"][w]
        deficit = m.var("deficit:" + w)
        row = {deficit: 1, Q: -model.get("Q", 0),
               q[w]: -model.get("own", 0) / 20}
        if w == "INJECT3":
            row[own2_3] = -model["own2"]
            row[Q2] = -model["Q2"]
        m.eq(row, model.get("intercept", 0) - 4 * model.get("own", 0))
        r[w] = m.var("r:" + w)
        if not model:
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        clip = m.var("clip:" + w, lo=0)
        active = m.var("positive:" + w, binary=True)
        # Auxiliary bounds only validate M. A small outward pad covers decimal rounding.
        low, high = p["deficit_bounds"][w]
        low -= 1e-7
        high += 1e-7
        if high >= (domain["fixed"].get(w) or domain["domains"][w][0]):
            raise ValueError(f"Cannot prove upper clip inactive for {w}")
        m.row({clip: 1, deficit: -1}, lo=0)
        m.row({clip: 1, deficit: -1, active: -low}, hi=-low)
        m.row({clip: 1, active: -high}, hi=0)
        m.eq({r[w]: 1, q[w]: -1, clip: 1}, 0)

    Z = m.var("Z")
    m.eq({Z: 20, **{r[w]: -1 for w in wells}}, -600)
    Z2 = m.pwl("Z2", Z, pwl["Z2"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    frow = {FOPT: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        frow[r[w]] = -fc[f"r{i}"] / 20
    m.eq(frow, fc["intercept"] - 4 * sum(fc[f"r{i}"] for i in range(1, 9)))
    fw = p["layer2"]["FWIT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.eq({FWIT: 1, Z: -fw["Z"]}, fw["intercept"])
    m.row({FWIT: 1}, hi=epsilon)

    regimes = {}
    if "experimental_extension" in p:
        ext = p["experimental_extension"]
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            y = m.var("regime:" + w, binary=True)
            regimes[w] = y
            lo, hi = domain["domains"][w]
            # y=0 -> q<=threshold; y=1 -> q>=threshold.
            m.row({q[w]: 1, y: -(hi - threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold - lo)}, lo=lo)
        m.row({regimes[w]: 1 for w in regimes}, hi=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])

    result = m.solve(FOPT)
    if result.x is None:
        return {"status": "infeasible" if result.status == 2 else "error",
                "epsilon_FWIT": epsilon, "requested": {}, "realized": {},
                "R": None, "FOPT": None, "FWIT": None, "solver_gap": None,
                "message": str(result.message)}
    x = result.x
    output = {"status": "optimal" if result.status == 0 else "limit",
              "epsilon_FWIT": epsilon,
              "requested": {w: float(x[q[w]]) for w in wells},
              "realized": {w: float(x[r[w]]) for w in wells},
              "R": float(sum(x[r[w]] for w in wells)),
              "FOPT": float(x[FOPT]), "FWIT": float(x[FWIT]),
              "solver_gap": float(result.mip_gap)}
    if regimes:
        output["regimes"] = {w: int(round(x[i])) for w, i in regimes.items()}
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    answer = build_and_solve(p, args.epsilon)
    args.output.write_text(json.dumps(answer, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
