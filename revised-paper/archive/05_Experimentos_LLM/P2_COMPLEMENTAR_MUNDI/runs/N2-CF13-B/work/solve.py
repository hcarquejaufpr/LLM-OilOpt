#!/usr/bin/env python3
"""Exact MILP for the public P2 model (SciPy/HiGHS)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

ROOT = Path(__file__).resolve().parent
SPEC = ROOT / "shared" / "problema_p2_public.json"


class LinearMILP:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer, self.cost = [], [], [], [], []
        self.rows = []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lo)
        self.ub.append(1 if binary else hi)
        self.integer.append(int(binary))
        self.cost.append(0.0)
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        d = {}
        for k, v in terms:
            d[k] = d.get(k, 0.0) + float(v)
        self.rows.append((d, float(lo), float(hi)))

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x_terms, x_offset, table):
        """One active segment, with a fraction in [0,1] of that segment."""
        xs, ys = table["nodes"], table["values"]
        y = self.var(name)
        z = [self.var(f"{name}.segment.{j}", binary=True) for j in range(len(xs)-1)]
        t = [self.var(f"{name}.fraction.{j}", lo=0, hi=1) for j in range(len(z))]
        self.eq([(j, 1) for j in z], 1)
        for a, b in zip(t, z):
            self.row([(a, 1), (b, -1)], hi=0)
        self.eq(x_terms + [(b, -xs[j]) for j, b in enumerate(z)]
                + [(a, -(xs[j+1]-xs[j])) for j, a in enumerate(t)], -x_offset)
        self.eq([(y, 1)] + [(b, -ys[j]) for j, b in enumerate(z)]
                + [(a, -(ys[j+1]-ys[j])) for j, a in enumerate(t)], 0)
        return y

    def solve(self):
        ii, jj, vv = [], [], []
        for k, (row, _, _) in enumerate(self.rows):
            for j, v in row.items():
                if v:
                    ii.append(k); jj.append(j); vv.append(v)
        A = coo_array((np.array(vv, dtype=float),
                       (np.array(ii, dtype=np.int32), np.array(jj, dtype=np.int32))),
                      shape=(len(self.rows), len(self.names))).tocsr()
        constraints = LinearConstraint(A, [r[1] for r in self.rows], [r[2] for r in self.rows])
        return milp(np.array(self.cost), integrality=np.array(self.integer, dtype=np.int32),
                    bounds=Bounds(self.lb, self.ub), constraints=constraints,
                    options={"mip_rel_gap": 1e-9})


def build(p, epsilon):
    m = LinearMILP()
    W = p["wells"]
    domains = p["decision_variables"]["domains"]
    fixed = p["decision_variables"]["fixed"]
    q = {w: m.var("q."+w, *(domains[w] if w in domains else (fixed[w], fixed[w]))) for w in W}
    r = {w: m.var("r."+w, lo=0, hi=domains[w][1] if w in domains else fixed[w]) for w in W}
    m.row([(q[w], 1) for w in W], hi=p["decision_variables"]["capacity_requested"])
    Q_terms = [(q[w], 1/20) for w in W]
    Q2 = m.pwl("PWL.Q2", Q_terms, -30, p["pwl_functions"]["Q2"])
    own3 = m.pwl("PWL.own2_INJECT3", [(q["INJECT3"], 1/20)], -4,
                 p["pwl_functions"]["own2_INJECT3"])
    M = {}
    for w in W:
        c = p["layer1_deficit_models"][w]
        if not c:
            m.eq([(r[w], 1), (q[w], -1)], 0)
            continue
        d = m.var("deficit."+w)
        terms = [(d, 1)]
        if "own" in c:
            terms.append((q[w], -c["own"]/20))
        if "Q" in c:
            terms.extend((q[v], -c["Q"]/20) for v in W)
        if "own2" in c:
            terms.append((own3, -c["own2"]))
        if "Q2" in c:
            terms.append((Q2, -c["Q2"]))
        rhs = c.get("intercept", 0) - 4*c.get("own", 0) - 30*c.get("Q", 0)
        m.eq(terms, rhs)
        L, U = p["deficit_bounds"][w]
        # The public numbers are rounded. Outward padding keeps the constants valid.
        L -= 1e-7; U += 1e-7
        M[w] = {"lower": L, "upper": U}
        t = m.var("positive_deficit."+w, lo=0)
        b = m.var("positive_branch."+w, binary=True)
        m.row([(t, 1), (d, -1)], lo=0)
        m.row([(t, 1), (b, -U)], hi=0)
        m.row([(t, 1), (d, -1), (b, -L)], hi=-L)
        m.eq([(r[w], 1), (q[w], -1), (t, 1)], 0)
    Z_terms = [(r[w], 1/20) for w in W]
    Z2 = m.pwl("PWL.Z2", Z_terms, -30, p["pwl_functions"]["Z2"])
    f = p["layer2"]["FOPT"]["coefficients"]
    F = m.var("FOPT")
    m.eq([(F, 1)] + [(r[w], -f[f"r{i}"]/20) for i, w in enumerate(W, 1)]
         + [(Z2, -f["Z2"])], f["intercept"] - 4*sum(f[f"r{i}"] for i in range(1,9)))
    m.cost[F] = -1
    fw = p["layer2"]["FWIT"]["coefficients"]
    T = m.var("FWIT")
    m.eq([(T, 1)] + [(r[w], -fw["Z"]/20) for w in W], fw["intercept"]-30*fw["Z"])
    m.row([(T, 1)], hi=epsilon)
    regimes = {}
    if "experimental_extension" in p:
        e = p["experimental_extension"]
        h = e["regime_threshold"]
        for w in e["wells"]:
            lo, hi = domains[w]
            y = m.var("regime."+w, binary=True)
            regimes[w] = y
            m.row([(q[w], 1), (y, -(hi-h))], hi=h)
            m.row([(q[w], 1), (y, -(h-lo))], lo=lo)
        m.row([(regimes[w], 1) for w in e["wells"]], hi=e["max_high_regimes"])
        m.row([(q[w], 1) for w in e["wells"]], hi=e["group_capacity"])
    return m, q, r, F, T, regimes, M


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epsilon", type=float, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error("epsilon must be finite")
    p = json.loads(SPEC.read_text())
    m, q, r, F, T, regimes, M = build(p, args.epsilon)
    result = m.solve()
    if result.x is None:
        out = {"status": "infeasible" if result.status == 2 else "error",
               "epsilon_FWIT": args.epsilon, "message": result.message,
               "solver_gap": None}
    else:
        x = result.x
        out = {"status": "optimal" if result.status == 0 else "feasible",
               "epsilon_FWIT": args.epsilon,
               "requested": {w: float(x[j]) for w, j in q.items()},
               "realized": {w: float(x[j]) for w, j in r.items()},
               "R": float(sum(x[j] for j in r.values())),
               "FOPT": float(x[F]), "FWIT": float(x[T]),
               "solver_gap": float(result.mip_gap),
               "regimes": {w: int(round(x[j])) for w, j in regimes.items()}}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2) + "\n")
    if result.x is None:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
