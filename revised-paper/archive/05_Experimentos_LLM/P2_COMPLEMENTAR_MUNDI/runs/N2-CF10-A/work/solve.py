#!/usr/bin/env python3
"""Exact MILP for the public P2 model. Requires scipy (HiGHS MILP)."""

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
        self.lb = []
        self.ub = []
        self.integrality = []
        self.rows = []
        self.row_lb = []
        self.row_ub = []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lo)
        self.ub.append(1.0 if binary else hi)
        self.integrality.append(1 if binary else 0)
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.row_lb.append(lo)
        self.row_ub.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, nodes, values):
        """Graph of consecutive linear segments; no extrapolation."""
        assert len(nodes) == len(values) and len(nodes) >= 2
        z = [self.var(f"{name}_segment_{j}", binary=True) for j in range(len(nodes)-1)]
        t = [self.var(f"{name}_fraction_{j}", lo=0, hi=1) for j in range(len(z))]
        f = self.var(name)
        self.eq({j: 1 for j in z}, 1)
        for tj, zj in zip(t, z):
            self.row({tj: 1, zj: -1}, hi=0)
        self.eq({x: 1, **{zj: -nodes[j] for j, zj in enumerate(z)},
                 **{tj: -(nodes[j+1]-nodes[j]) for j, tj in enumerate(t)}}, 0)
        self.eq({f: 1, **{zj: -values[j] for j, zj in enumerate(z)},
                 **{tj: -(values[j+1]-values[j]) for j, tj in enumerate(t)}}, 0)
        return f

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, val in row.items():
                ii.append(i); jj.append(j); vv.append(val)
        a = coo_array((np.asarray(vv, dtype=float),
                       (np.asarray(ii, dtype=np.int32), np.asarray(jj, dtype=np.int32))),
                      shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1
        return milp(c, integrality=np.asarray(self.integrality, dtype=np.int32),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(a, self.row_lb, self.row_ub),
                    options={"mip_rel_gap": 1e-9, "time_limit": 300})


def build(epsilon):
    m = Model()
    q = {}
    for w in WELLS:
        if w in DATA["decision_variables"]["fixed"]:
            v = DATA["decision_variables"]["fixed"][w]
            q[w] = m.var("q_"+w, v, v)
        else:
            lo, hi = DATA["decision_variables"]["domains"][w]
            q[w] = m.var("q_"+w, lo, hi)
    m.row({j: 1 for j in q.values()}, hi=DATA["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{j: -1 for j in q.values()}}, -600)
    own3 = m.var("own_INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    p = DATA["pwl_functions"]
    own3_sq = m.pwl("own2_INJECT3", own3, p["own2_INJECT3"]["nodes"], p["own2_INJECT3"]["values"])
    Q_sq = m.pwl("Q2", Q, p["Q2"]["nodes"], p["Q2"]["values"])

    r = {}
    d = {}
    clip = {}
    for w in WELLS:
        r[w] = m.var("r_"+w)
        terms = DATA["layer1_deficit_models"][w]
        if not terms:
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d[w] = m.var("deficit_"+w)
        own = None
        if "own" in terms:
            own = m.var("own_"+w) if w != "INJECT3" else own3
            if w != "INJECT3":
                m.eq({own: 20, q[w]: -1}, -80)
        expr = {d[w]: 1}
        for key, idx in (("Q", Q), ("own", own), ("Q2", Q_sq), ("own2", own3_sq)):
            if key in terms:
                expr[idx] = expr.get(idx, 0) - terms[key]
        m.eq(expr, terms.get("intercept", 0))
        lower, upper = DATA["deficit_bounds"][w]
        # Decimal public bounds are expanded only as Big-M constants. They are
        # never imposed as bounds on deficit or realized variables.
        L, U = lower - 1e-6, upper + 1e-6
        assert L < 0 < U
        q_min = (DATA["decision_variables"]["fixed"].get(w) or
                 DATA["decision_variables"]["domains"][w][0])
        assert U < q_min, "Upper clipping branch cannot be eliminated"
        clip[w] = m.var("clip_"+w, lo=0)
        b = m.var("positive_"+w, binary=True)
        m.row({clip[w]: 1, d[w]: -1}, lo=0)
        m.row({clip[w]: 1, d[w]: -1, b: -L}, hi=-L)
        m.row({clip[w]: 1, b: -U}, hi=0)
        m.eq({r[w]: 1, q[w]: -1, clip[w]: 1}, 0)

    Z = m.var("Z")
    m.eq({Z: 20, **{j: -1 for j in r.values()}}, -600)
    Z_sq = m.pwl("Z2", Z, p["Z2"]["nodes"], p["Z2"]["values"])
    fopt = m.var("FOPT")
    fc = DATA["layer2"]["FOPT"]["coefficients"]
    # real_i = (r_i - 80)/20
    m.eq({fopt: 1, Z_sq: -fc["Z2"],
          **{r[w]: -fc[f"r{i}"]/20 for i, w in enumerate(WELLS, 1)}},
         fc["intercept"] - 4*sum(fc[f"r{i}"] for i in range(1, 9)))
    fwit = m.var("FWIT")
    wc = DATA["layer2"]["FWIT"]["coefficients"]
    m.eq({fwit: 1, Z: -wc["Z"]}, wc["intercept"])
    m.row({fwit: 1}, hi=epsilon)

    ext = DATA["experimental_extension"]
    regimes = {}
    for w in ext["wells"]:
        y = m.var("regime_"+w, binary=True)
        regimes[w] = y
        lo, hi = DATA["decision_variables"]["domains"][w]
        h = ext["regime_threshold"]
        m.row({q[w]: 1, y: -(hi-h)}, hi=h)
        m.row({q[w]: 1, y: -(h-lo)}, lo=lo)
    m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    m.row({y: 1 for y in regimes.values()}, hi=ext["max_high_regimes"])
    return m, q, r, fopt, fwit, regimes


def interpolate(x, nodes, values):
    if x < nodes[0]-1e-6 or x > nodes[-1]+1e-6:
        raise ValueError("PWL argument outside public nodes")
    for j in range(len(nodes)-1):
        if x <= nodes[j+1]+1e-8:
            t = (x-nodes[j])/(nodes[j+1]-nodes[j])
            return values[j] + t*(values[j+1]-values[j])
    return values[-1]


def check_solution(q, r, fopt, fwit, epsilon):
    """Independent evaluation of all public functions at the MILP solution."""
    limits = DATA["decision_variables"]
    for w, value in q.items():
        lo, hi = ([limits["fixed"][w]]*2 if w in limits["fixed"]
                  else limits["domains"][w])
        if value < lo-1e-6 or value > hi+1e-6:
            raise ValueError(f"Requested domain violated for {w}")
    if sum(q.values()) > limits["capacity_requested"]+1e-6:
        raise ValueError("Requested capacity violated")
    ext = DATA["experimental_extension"]
    if sum(q[w] for w in ext["wells"]) > ext["group_capacity"]+1e-6:
        raise ValueError("Experimental group capacity violated")
    p = DATA["pwl_functions"]
    Q = (sum(q.values())-600)/20
    for w in WELLS:
        a = DATA["layer1_deficit_models"][w]
        own = (q[w]-80)/20
        d = a.get("intercept", 0) + a.get("own", 0)*own + a.get("Q", 0)*Q
        if "own2" in a:
            x = p["own2_INJECT3"]
            d += a["own2"]*interpolate(own, x["nodes"], x["values"])
        if "Q2" in a:
            x = p["Q2"]
            d += a["Q2"]*interpolate(Q, x["nodes"], x["values"])
        expected = q[w] - min(max(d, 0), q[w])
        if abs(expected-r[w]) > 2e-5:
            raise ValueError(f"Realized rate mismatch for {w}: {expected} vs {r[w]}")
    Z = (sum(r.values())-600)/20
    x = p["Z2"]
    z2 = interpolate(Z, x["nodes"], x["values"])
    c = DATA["layer2"]["FOPT"]["coefficients"]
    expected_fopt = c["intercept"] + sum(c[f"r{i}"]*(r[w]-80)/20
                                         for i, w in enumerate(WELLS, 1)) + c["Z2"]*z2
    wc = DATA["layer2"]["FWIT"]["coefficients"]
    expected_fwit = wc["intercept"] + wc["Z"]*Z
    if abs(fopt-expected_fopt) > 0.01 or abs(fwit-expected_fwit) > 0.01:
        raise ValueError("Layer 2 output mismatch")
    if fwit > epsilon + 0.01:
        raise ValueError("Epsilon violated")
    return {"FOPT_residual": abs(fopt-expected_fopt), "FWIT_residual": abs(fwit-expected_fwit)}


def run(epsilon):
    if not math.isfinite(epsilon):
        raise ValueError("epsilon must be finite")
    m, qidx, ridx, fidx, widx, yidx = build(epsilon)
    res = m.solve(fidx)
    out = {"status": "optimal" if res.status == 0 else
           "infeasible" if res.status == 2 else "limit" if res.status == 1 else "error",
           "epsilon_FWIT": epsilon, "requested": None, "realized": None,
           "R": None, "FOPT": None, "FWIT": None,
           "solver_gap": float(res.mip_gap) if getattr(res, "mip_gap", None) is not None else None,
           "regimes": None}
    if res.x is not None:
        q = {w: float(res.x[j]) for w, j in qidx.items()}
        r = {w: float(res.x[j]) for w, j in ridx.items()}
        out.update(requested=q, realized=r, R=sum(r.values()), FOPT=float(res.x[fidx]),
                   FWIT=float(res.x[widx]), regimes={w: int(round(res.x[j])) for w, j in yidx.items()})
        if res.status == 0:
            check_solution(q, r, out["FOPT"], out["FWIT"], epsilon)
            ext = DATA["experimental_extension"]
            if sum(out["regimes"].values()) > ext["max_high_regimes"]:
                raise ValueError("Too many high regimes")
            for w, y in out["regimes"].items():
                if y == 0 and q[w] > ext["regime_threshold"]+1e-6:
                    raise ValueError(f"Low regime violated for {w}")
                if y == 1 and q[w] < ext["regime_threshold"]-1e-6:
                    raise ValueError(f"High regime violated for {w}")
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        result = run(args.epsilon)
    except Exception as exc:
        result = {"status": "error", "epsilon_FWIT": args.epsilon,
                  "requested": None, "realized": None, "R": None, "FOPT": None,
                  "FWIT": None, "solver_gap": None, "regimes": None,
                  "error": f"{type(exc).__name__}: {exc}"}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if result["status"] == "error":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
