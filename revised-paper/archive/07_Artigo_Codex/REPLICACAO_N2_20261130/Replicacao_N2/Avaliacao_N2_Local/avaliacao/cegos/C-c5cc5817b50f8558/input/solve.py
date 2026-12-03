#!/usr/bin/env python3
"""Exact MILP for the public P2 problem; no private inputs or simulation."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class MILP:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({i: float(v) for i, v in terms.items() if v})
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def le(self, terms, rhs):
        self.row(terms, hi=rhs)

    def pwl(self, label, argument, spec):
        """Convex weights with one active adjacent-node segment (SOS2 as MILP)."""
        xs, ys = spec["nodes"], spec["values"]
        assert len(xs) == len(ys) and len(xs) >= 2
        assert all(a < b for a, b in zip(xs, xs[1:]))
        lam = [self.var(f"{label}.lambda.{j}", 0) for j in range(len(xs))]
        seg = [self.var(f"{label}.segment.{j}", binary=True) for j in range(len(xs)-1)]
        value = self.var(f"{label}.value")
        self.eq({i: 1 for i in lam}, 1)
        self.eq({i: 1 for i in seg}, 1)
        self.eq({argument: 1, **{i: -x for i, x in zip(lam, xs)}}, 0)
        self.eq({value: 1, **{i: -y for i, y in zip(lam, ys)}}, 0)
        for j, i in enumerate(lam):
            adjacent = ([seg[j-1]] if j else []) + ([seg[j]] if j < len(seg) else [])
            self.le({i: 1, **{k: -1 for k in adjacent}}, 0)
        return value

    def solve(self, objective):
        ri, ci, data = [], [], []
        for row_index, terms in enumerate(self.rows):
            for col_index, value in terms.items():
                ri.append(row_index); ci.append(col_index); data.append(value)
        matrix = coo_array((np.array(data, dtype=float),
                            (np.array(ri, dtype=np.int32), np.array(ci, dtype=np.int32))),
                           shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1 / 100000.0
        return milp(c, integrality=np.array(self.integer, dtype=np.int32),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix, self.row_lower, self.row_upper),
                    options={"mip_rel_gap": 1e-9})


def construct(p, epsilon):
    m = MILP()
    wells = p["wells"]
    dvar = p["decision_variables"]
    q = {}
    for w in wells:
        lo, hi = ([dvar["fixed"][w]] * 2 if w in dvar["fixed"]
                  else dvar["domains"][w])
        q[w] = m.var(f"q.{w}", lo, hi)
    m.le({q[w]: 1 for w in wells}, dvar["capacity_requested"])

    Q = m.var("Q")
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own = {}
    for w in wells:
        own[w] = m.var(f"own.{w}")
        m.eq({own[w]: 20, q[w]: -1}, -80)
    pw = p["pwl_functions"]
    own2 = m.pwl("own2_INJECT3", own["INJECT3"], pw["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, pw["Q2"])

    r = {}
    for w in wells:
        dm = p["layer1_deficit_models"][w]
        deficit = m.var(f"deficit.{w}")
        terms = {deficit: 1}
        for key, i in (("own", own[w]), ("Q", Q), ("own2", own2), ("Q2", Q2)):
            if key in dm:
                terms[i] = terms.get(i, 0) - dm[key]
        m.eq(terms, dm.get("intercept", 0))

        # The public bounds are used only as valid Big-M constants. Since the
        # upper bound on deficit is below the minimum requested rate, clipping
        # at q is inactive everywhere in the feasible set.
        L, U = p["deficit_bounds"][w]
        q_min = dvar["fixed"].get(w, dvar["domains"].get(w, [None])[0])
        if U >= q_min:
            raise ValueError(f"Cannot prove upper clipping inactive for {w}")
        clipped = m.var(f"clipped.{w}", 0)
        active = m.var(f"clip_active.{w}", binary=True)
        m.row({clipped: 1, deficit: -1}, lo=0)       # clipped >= deficit
        m.le({clipped: 1, active: -U}, 0)           # clipped <= U active
        m.le({clipped: 1, deficit: -1, active: -L}, -L)
        r[w] = m.var(f"r.{w}")
        m.eq({r[w]: 1, q[w]: -1, clipped: 1}, 0)

    R = m.var("R")
    m.eq({R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl("Z2", Z, pw["Z2"])

    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    fterms = {FOPT: 1, Z2: -fc["Z2"]}
    for i, w in enumerate(wells, 1):
        fterms[r[w]] = -fc[f"r{i}"] / 20
    m.eq(fterms, fc["intercept"] - 4 * sum(fc[f"r{i}"] for i in range(1, 9)))

    fw = p["layer2"]["FWIT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.eq({FWIT: 1, Z: -fw["Z"]}, fw["intercept"])
    m.le({FWIT: 1}, epsilon)

    regimes = {}
    if "experimental_extension" in p:
        ext = p["experimental_extension"]
        t = ext["regime_threshold"]
        for w in ext["wells"]:
            regimes[w] = m.var(f"regime.{w}", binary=True)
            lo, hi = dvar["domains"][w]
            # y=0 => q<=t; y=1 => q>=t; equality belongs to either.
            m.le({q[w]: 1, regimes[w]: -(hi-t)}, t)
            m.row({q[w]: 1, regimes[w]: -(t-lo)}, lo=lo)
        m.le({regimes[w]: 1 for w in ext["wells"]}, ext["max_high_regimes"])
        m.le({q[w]: 1 for w in ext["wells"]}, ext["group_capacity"])
    return m, q, r, R, FOPT, FWIT, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    m, q, r, R, FOPT, FWIT, regimes = construct(p, args.epsilon)
    result = m.solve(FOPT)
    if result.status != 0 or result.x is None:
        raise RuntimeError(f"MILP status {result.status}: {result.message}")
    x = result.x
    output = {
        "status": "optimal",
        "epsilon_FWIT": args.epsilon,
        "requested": {w: float(x[i]) for w, i in q.items()},
        "realized": {w: float(x[i]) for w, i in r.items()},
        "R": float(x[R]), "FOPT": float(x[FOPT]), "FWIT": float(x[FWIT]),
        "solver_gap": float(result.mip_gap),
    }
    if regimes:
        output["regimes"] = {w: int(round(x[i])) for w, i in regimes.items()}
    args.output.write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
