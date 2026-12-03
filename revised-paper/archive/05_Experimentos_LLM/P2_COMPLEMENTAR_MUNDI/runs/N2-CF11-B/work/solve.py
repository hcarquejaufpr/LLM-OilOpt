#!/usr/bin/env python3
"""Exact MILP for the public P2 instance. Uses only scipy/HiGHS."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "shared" / "problema_p2_public.json"


class MILP:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer, self.cost = [], [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False, cost=0.0):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lo)
        self.ub.append(1.0 if binary else hi)
        self.integer.append(int(binary))
        self.cost.append(cost)
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({k: v for k, v in terms.items() if v != 0})
        self.row_lb.append(lo)
        self.row_ub.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, spec):
        xs, ys = spec["nodes"], spec["values"]
        y = self.var(name)
        seg = [self.var(f"{name}.segment.{j}", binary=True)
               for j in range(len(xs)-1)]
        frac = [self.var(f"{name}.fraction.{j}", lo=0, hi=1)
                for j in range(len(xs)-1)]
        self.eq({s: 1 for s in seg}, 1)
        self.eq({x: 1, **{s: -xs[j] for j, s in enumerate(seg)},
                 **{f: -(xs[j+1]-xs[j]) for j, f in enumerate(frac)}}, 0)
        self.eq({y: 1, **{s: -ys[j] for j, s in enumerate(seg)},
                 **{f: -(ys[j+1]-ys[j]) for j, f in enumerate(frac)}}, 0)
        for s, f in zip(seg, frac):
            self.row({f: 1, s: -1}, hi=0)
        return y

    def solve(self):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                ii.append(i); jj.append(j); vv.append(v)
        a = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.array(self.cost), integrality=np.array(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(a, self.row_lb, self.row_ub),
                    options={"mip_rel_gap": 1e-9})


def build(p, epsilon):
    m = MILP()
    wells = p["wells"]
    domains = p["decision_variables"]["domains"]
    fixed = p["decision_variables"]["fixed"]
    q = {}
    for w in wells:
        lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
        q[w] = m.var("q."+w, lo, hi)
    m.row({q[w]: 1 for w in wells}, hi=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var("own3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    own2 = m.pwl("own2_INJECT3", own3, p["pwl_functions"]["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, p["pwl_functions"]["Q2"])
    r = {}
    for w in wells:
        d = m.var("deficit."+w)
        md = p["layer1_deficit_models"][w]
        terms = {d: 1}
        if "own" in md:
            terms[q[w]] = terms.get(q[w], 0) - md["own"]/20
        if "Q" in md:
            terms[Q] = -md["Q"]
        if "own2" in md:
            terms[own2] = -md["own2"]
        if "Q2" in md:
            terms[Q2] = -md["Q2"]
        m.eq(terms, md.get("intercept", 0) - md.get("own", 0)*4)
        # Valid auxiliary interval implies d < q for all public domains.
        # Hence clip(d,0,q)=max(d,0), with no additional restriction on d.
        L, U = p["deficit_bounds"][w]
        qlo = fixed[w] if w in fixed else domains[w][0]
        if max(U, 0) >= qlo:
            raise ValueError(f"Cannot certify upper clipping inactive for {w}")
        c = m.var("clipped."+w)
        if L == U == 0:
            m.eq({c: 1}, 0)
        else:
            s = m.var("positive_deficit."+w, binary=True)
            m.row({c: 1, d: -1}, lo=0)
            m.row({c: 1}, lo=0)
            m.row({c: 1, d: -1, s: max(0, -L)}, hi=max(0, -L))
            m.row({c: 1, s: -max(0, U)}, hi=0)
        r[w] = m.var("r."+w)
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)
    R = m.var("R")
    m.eq({R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, p["pwl_functions"]["Z2"])
    fw = p["layer2"]["FWIT"]["coefficients"]
    m.row({Z: fw["Z"]}, hi=epsilon-fw["intercept"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    for i, w in enumerate(wells, 1):
        m.cost[r[w]] = -fc[f"r{i}"]/20000  # FOPT/1000, constant omitted
    m.cost[Z2] = -fc["Z2"]/1000
    regimes = {}
    if "experimental_extension" in p:
        e = p["experimental_extension"]
        T = e["regime_threshold"]
        for w in e["wells"]:
            y = m.var("regime."+w, binary=True)
            regimes[w] = y
            lo, hi = domains[w]
            # y=0 => q<=T; y=1 => q>=T. Both allow equality.
            m.row({q[w]: 1, y: -(hi-T)}, hi=T)
            m.row({q[w]: 1, y: -(T-lo)}, lo=lo)
        m.row({regimes[w]: 1 for w in e["wells"]}, hi=e["max_high_regimes"])
        m.row({q[w]: 1 for w in e["wells"]}, hi=e["group_capacity"])
    return m, q, r, R, Z, Z2, regimes


def interpolate(x, spec):
    xs, ys = spec["nodes"], spec["values"]
    for j in range(len(xs)-1):
        if x <= xs[j+1] + 1e-8:
            return ys[j]+(ys[j+1]-ys[j])*(x-xs[j])/(xs[j+1]-xs[j])
    raise ValueError("Solution outside PWL graph")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(DATA.read_text())
    m, q, r, R, Z, Z2, regimes = build(p, args.epsilon)
    result = m.solve()
    if result.x is None:
        output = {"status": "infeasible" if result.status == 2 else "error",
                  "epsilon_FWIT": args.epsilon, "requested": {}, "realized": {},
                  "R": None, "FOPT": None, "FWIT": None, "solver_gap": None}
    else:
        x = result.x
        requested = {w: float(x[k]) for w, k in q.items()}
        realized = {w: float(x[k]) for w, k in r.items()}
        total = sum(realized.values())
        z = (total-600)/20
        fc = p["layer2"]["FOPT"]["coefficients"]
        fw = p["layer2"]["FWIT"]["coefficients"]
        fopt = (fc["intercept"] + sum(fc[f"r{i}"]*(realized[w]-80)/20
                for i, w in enumerate(p["wells"], 1))
                + fc["Z2"]*interpolate(z, p["pwl_functions"]["Z2"]))
        output = {"status": "optimal" if result.status == 0 else "limit",
                  "epsilon_FWIT": args.epsilon, "requested": requested,
                  "realized": realized, "R": total, "FOPT": fopt,
                  "FWIT": fw["intercept"]+fw["Z"]*z,
                  "solver_gap": float(result.mip_gap)}
        if regimes:
            output["regimes"] = {w: int(round(x[k])) for w, k in regimes.items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
