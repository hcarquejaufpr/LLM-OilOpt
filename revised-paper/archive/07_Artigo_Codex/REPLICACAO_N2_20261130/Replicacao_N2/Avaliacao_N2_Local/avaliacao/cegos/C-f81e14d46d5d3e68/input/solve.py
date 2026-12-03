#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 problem."""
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
        self.names, self.lb, self.ub, self.integer, self.rows = [], [], [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lo)
        self.ub.append(1 if binary else hi)
        self.integer.append(int(binary))
        return i

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append((terms, lo, hi))

    def equal(self, terms, value):
        self.row(terms, value, value)

    def matrix(self):
        rr, cc, data = [], [], []
        for k, (terms, _, _) in enumerate(self.rows):
            for i, a in terms.items():
                if a:
                    rr.append(k)
                    cc.append(i)
                    data.append(a)
        A = coo_matrix((data, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return LinearConstraint(A, [r[1] for r in self.rows], [r[2] for r in self.rows])


def pwl(m, name, argument, spec):
    """Disjunctive segment graph; shared endpoints admit either adjacent segment."""
    xs, ys = spec["nodes"], spec["values"]
    assert len(xs) == len(ys) and all(b > a for a, b in zip(xs, xs[1:]))
    value = m.var(name, min(ys), max(ys))
    segments = [m.var(f"{name}.seg{j}", binary=True) for j in range(len(xs)-1)]
    offsets = [m.var(f"{name}.offset{j}", 0, 1) for j in range(len(xs)-1)]
    m.equal({s: 1 for s in segments}, 1)
    for s, t in zip(segments, offsets):
        m.row({t: 1, s: -1}, hi=0)
    m.equal({argument: 1, **{s: -xs[j] for j, s in enumerate(segments)},
             **{t: -(xs[j+1]-xs[j]) for j, t in enumerate(offsets)}}, 0)
    m.equal({value: 1, **{s: -ys[j] for j, s in enumerate(segments)},
             **{t: -(ys[j+1]-ys[j]) for j, t in enumerate(offsets)}}, 0)
    return value


def build(p, epsilon):
    m = Model()
    wells = p["wells"]
    fixed = p["decision_variables"]["fixed"]
    domains = p["decision_variables"]["domains"]
    q = {w: m.var(f"q.{w}", *([fixed[w]]*2 if w in fixed else domains[w])) for w in wells}
    m.row({v: 1 for v in q.values()}, hi=p["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.equal({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own = {w: m.var(f"own.{w}") for w in wells}
    for w in wells:
        m.equal({own[w]: 20, q[w]: -1}, -80)
    f = p["pwl_functions"]
    own2 = pwl(m, "own2.INJECT3", own["INJECT3"], f["own2_INJECT3"])
    Q2 = pwl(m, "Q2", Q, f["Q2"])
    r = {}
    for w in wells:
        c = p["layer1_deficit_models"][w]
        d = m.var(f"deficit.{w}")
        terms = {d: 1, own[w]: -c.get("own", 0), Q: -c.get("Q", 0)}
        if w == "INJECT3":
            terms[own2] = -c["own2"]
            terms[Q2] = -c["Q2"]
        m.equal(terms, c.get("intercept", 0))
        # All public upper deficit bounds are smaller than the corresponding
        # minimum requested rate, so clip(d,0,q) = max(d,0) everywhere feasible.
        lower, upper = p["deficit_bounds"][w]
        qmin = fixed[w] if w in fixed else domains[w][0]
        if upper >= qmin:
            raise ValueError(f"Clipping simplification invalid for {w}")
        margin = 1e-6
        positive = max(0.0, upper) + margin
        negative = max(0.0, -lower) + margin
        t = m.var(f"clipped_deficit.{w}", 0)
        b = m.var(f"deficit_positive.{w}", binary=True)
        m.row({t: 1, d: -1}, lo=0)
        m.row({t: 1, b: -positive}, hi=0)
        m.row({t: 1, d: -1, b: negative}, hi=negative)
        r[w] = m.var(f"r.{w}")
        m.equal({r[w]: 1, q[w]: -1, t: 1}, 0)
    R = m.var("R")
    m.equal({R: 1, **{v: -1 for v in r.values()}}, 0)
    Z = m.var("Z")
    m.equal({Z: 20, R: -1}, -600)
    Z2 = pwl(m, "Z2", Z, f["Z2"])
    fc = p["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    m.equal({FOPT: 1, Z2: -fc["Z2"],
             **{r[w]: -fc[f"r{i}"]/20 for i, w in enumerate(wells, 1)}},
            fc["intercept"] - sum(fc[f"r{i}"]*80/20 for i in range(1, 9)))
    fw = p["layer2"]["FWIT"]["coefficients"]
    FWIT = m.var("FWIT")
    m.equal({FWIT: 1, Z: -fw["Z"]}, fw["intercept"])
    m.row({FWIT: 1}, hi=epsilon)
    regimes = {}
    if "experimental_extension" in p:
        e = p["experimental_extension"]
        threshold = e["regime_threshold"]
        for w in e["wells"]:
            lo, hi = domains[w]
            y = m.var(f"regime.{w}", binary=True)
            regimes[w] = y
            # y=0 => q<=threshold; y=1 => q>=threshold.
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({v: 1 for v in regimes.values()}, hi=e["max_high_regimes"])
        m.row({q[w]: 1 for w in e["wells"]}, hi=e["group_capacity"])
    return m, q, r, R, FOPT, FWIT, regimes


def solve(epsilon, output):
    if not math.isfinite(epsilon):
        raise ValueError("epsilon must be finite")
    p = json.loads(PUBLIC.read_text())
    m, q, r, R, FOPT, FWIT, regimes = build(p, epsilon)
    objective = np.zeros(len(m.names))
    objective[FOPT] = -1
    result = milp(objective, integrality=m.integer,
                  bounds=Bounds(m.lb, m.ub), constraints=m.matrix(),
                  options={"mip_rel_gap": 1e-9, "time_limit": 110})
    raw_gap = getattr(result, "mip_gap", None)
    gap = float(raw_gap) if raw_gap is not None and math.isfinite(raw_gap) else None
    payload = {"status": "optimal" if result.status == 0 else
               "infeasible" if result.status == 2 else "solver_error",
               "epsilon_FWIT": epsilon, "requested": None, "realized": None,
               "R": None, "FOPT": None, "FWIT": None,
               "solver_gap": gap}
    if result.x is not None:
        x = result.x
        payload.update(requested={w: float(x[v]) for w, v in q.items()},
                       realized={w: float(x[v]) for w, v in r.items()},
                       R=float(x[R]), FOPT=float(x[FOPT]), FWIT=float(x[FWIT]))
        if regimes:
            payload["regimes"] = {w: int(round(x[v])) for w, v in regimes.items()}
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    return result.status


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    raise SystemExit(0 if solve(args.epsilon, args.output) == 0 else 1)
