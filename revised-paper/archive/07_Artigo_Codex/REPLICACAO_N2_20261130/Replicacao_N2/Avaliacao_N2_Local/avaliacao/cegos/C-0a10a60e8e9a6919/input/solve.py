#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 mathematical problem."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "shared" / "problema_p2_public.json").read_text())


class Model:
    def __init__(self):
        self.names, self.lo, self.hi, self.integer = [], [], [], []
        self.rows, self.lower, self.upper = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, integer=False):
        j = len(self.names)
        self.names.append(name)
        self.lo.append(lo)
        self.hi.append(hi)
        self.integer.append(int(integer))
        return j

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append(terms)
        self.lower.append(lo)
        self.upper.append(hi)

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                if value:
                    ii.append(i); jj.append(j); vv.append(value)
        a = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -0.001
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lo, self.hi),
                    constraints=LinearConstraint(a, self.lower, self.upper),
                    options={"mip_rel_gap": 1e-9})


def pwl(m, name, argument, value, nodes, values):
    """Disaggregated adjacent-segment formulation; t_j is local fraction times b_j."""
    assert len(nodes) == len(values) and len(nodes) >= 2
    assert all(nodes[j] < nodes[j+1] for j in range(len(nodes)-1))
    bs, ts = [], []
    for j in range(len(nodes)-1):
        b = m.var(f"{name}.segment.{j}", 0, 1, True)
        t = m.var(f"{name}.fraction.{j}", 0, 1)
        m.row({t: 1, b: -1}, hi=0)
        bs.append(b); ts.append(t)
    m.row({b: 1 for b in bs}, lo=1, hi=1)
    xr = {argument: 1}
    vr = {value: 1}
    for j, (b, t) in enumerate(zip(bs, ts)):
        xr[b] = -nodes[j]
        xr[t] = -(nodes[j+1]-nodes[j])
        vr[b] = -values[j]
        vr[t] = -(values[j+1]-values[j])
    m.row(xr, lo=0, hi=0)
    m.row(vr, lo=0, hi=0)


def build(epsilon):
    m = Model()
    wells = DATA["wells"]
    domains = DATA["decision_variables"]["domains"]
    q = {}
    for w in wells:
        lo, hi = ([DATA["decision_variables"]["fixed"][w]] * 2
                  if w in DATA["decision_variables"]["fixed"] else domains[w])
        q[w] = m.var(f"q.{w}", lo, hi)
    m.row({v: 1 for v in q.values()}, hi=DATA["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    m.row({Q: 1, **{v: -1/20 for v in q.values()}}, lo=-30, hi=-30)
    own3 = m.var("own.INJECT3")
    m.row({own3: 1, q["INJECT3"]: -1/20}, lo=-4, hi=-4)
    pvalues = {}
    for name, arg in (("own2_INJECT3", own3), ("Q2", Q)):
        p = DATA["pwl_functions"][name]
        v = m.var(f"pwl.{name}")
        pwl(m, name, arg, v, p["nodes"], p["values"])
        pvalues[name] = v

    r = {}
    for w in wells:
        coeff = DATA["layer1_deficit_models"][w]
        d = m.var(f"deficit.{w}")
        terms = {d: 1}
        own_coeff = coeff.get("own", 0)
        if own_coeff:
            terms[q[w]] = -own_coeff/20
        if coeff.get("Q"):
            terms[Q] = -coeff["Q"]
        if coeff.get("own2"):
            terms[pvalues["own2_INJECT3"]] = -coeff["own2"]
        if coeff.get("Q2"):
            terms[pvalues["Q2"]] = -coeff["Q2"]
        constant = coeff.get("intercept", 0) - 4*own_coeff
        m.row(terms, lo=constant, hi=constant)
        c = m.var(f"clip.{w}", lo=0)
        if coeff:
            # Public interval bounds are used only as Big-M coefficients.
            L, U = DATA["deficit_bounds"][w]
            L -= 1e-7; U += 1e-7
            assert U < (qlo := m.lo[q[w]]), (w, U, qlo)
            y = m.var(f"positive_deficit.{w}", 0, 1, True)
            m.row({c: 1, d: -1}, lo=0)
            m.row({c: 1, d: -1, y: -L}, hi=-L)
            m.row({c: 1, y: -U}, hi=0)
        else:
            m.row({c: 1}, lo=0, hi=0)
        r[w] = m.var(f"r.{w}")
        m.row({r[w]: 1, q[w]: -1, c: 1}, lo=0, hi=0)

    Z = m.var("Z")
    m.row({Z: 1, **{v: -1/20 for v in r.values()}}, lo=-30, hi=-30)
    p = DATA["pwl_functions"]["Z2"]
    z2 = m.var("pwl.Z2")
    pwl(m, "Z2", Z, z2, p["nodes"], p["values"])

    f = DATA["layer2"]["FOPT"]["coefficients"]
    fopt = m.var("FOPT")
    frow = {fopt: 1, z2: -f["Z2"]}
    for i, w in enumerate(wells, 1):
        frow[r[w]] = -f[f"r{i}"]/20
    fconstant = f["intercept"] - 4*sum(f[f"r{i}"] for i in range(1, 9))
    m.row(frow, lo=fconstant, hi=fconstant)

    fw = DATA["layer2"]["FWIT"]["coefficients"]
    fwit = m.var("FWIT")
    fwrow = {fwit: 1}
    for v in r.values():
        fwrow[v] = -fw["Z"]/20
    fwconstant = fw["intercept"] - 30*fw["Z"]
    m.row(fwrow, lo=fwconstant, hi=fwconstant)
    m.row({fwit: 1}, hi=epsilon)

    regimes = {}
    ext = DATA.get("experimental_extension")
    if ext:
        threshold = ext["regime_threshold"]
        for w in ext["wells"]:
            y = m.var(f"regime.{w}", 0, 1, True)
            regimes[w] = y
            lo, hi = domains[w]
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({v: 1 for v in regimes.values()}, hi=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    return m, q, r, regimes, fopt, fwit


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = {"status": "error", "epsilon_FWIT": args.epsilon if math.isfinite(args.epsilon) else None,
              "requested": None, "realized": None, "R": None,
              "FOPT": None, "FWIT": None, "solver_gap": None}
    if DATA.get("experimental_extension"):
        result["regimes"] = None
    try:
        if not math.isfinite(args.epsilon):
            raise ValueError("epsilon must be finite")
        m, q, r, regimes, fopt, fwit = build(args.epsilon)
        sol = m.solve(fopt)
        status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded"}.get(sol.status, "error")
        result["status"] = status
        if sol.x is not None:
            x = sol.x
            result.update(requested={w: float(x[j]) for w, j in q.items()},
                          realized={w: float(x[j]) for w, j in r.items()},
                          R=float(sum(x[j] for j in r.values())),
                          FOPT=float(x[fopt]), FWIT=float(x[fwit]),
                          solver_gap=float(sol.mip_gap) if hasattr(sol, "mip_gap") else None)
            if regimes:
                result["regimes"] = {w: int(round(x[j])) for w, j in regimes.items()}
        if status == "error":
            result["error"] = str(sol.message)
    except Exception as exc:
        result["error"] = f"{type(exc).__name__}: {exc}"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if result["status"] == "error":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
