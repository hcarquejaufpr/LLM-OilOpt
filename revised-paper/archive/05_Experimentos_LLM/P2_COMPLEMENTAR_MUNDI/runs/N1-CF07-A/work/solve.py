#!/usr/bin/env python3
"""Exact MILP for the public P2 instance. Requires scipy and numpy."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "shared/problema_p2_public.json").read_text())
WELLS = DATA["wells"]


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality, self.obj = [], [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lb=-np.inf, ub=np.inf, binary=False):
        j = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lb)
        self.ub.append(1.0 if binary else ub)
        self.integrality.append(int(binary))
        self.obj.append(0.0)
        return j

    def row(self, terms, lb=-np.inf, ub=np.inf):
        self.rows.append({j: v for j, v in terms.items() if v != 0})
        self.row_lb.append(lb)
        self.row_ub.append(ub)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, label, argument, nodes, values):
        """One selected segment; local coordinates give exact closed graph."""
        y = self.var(label)
        b = [self.var(f"{label}.segment.{k}", binary=True)
             for k in range(len(nodes) - 1)]
        t = [self.var(f"{label}.fraction.{k}", lb=0, ub=1)
             for k in range(len(nodes) - 1)]
        self.eq({v: 1 for v in b}, 1)
        for bk, tk in zip(b, t):
            self.row({tk: 1, bk: -1}, ub=0)
        self.eq({argument: 1, **{bk: -nodes[k] for k, bk in enumerate(b)},
                 **{tk: -(nodes[k+1]-nodes[k]) for k, tk in enumerate(t)}}, 0)
        self.eq({y: 1, **{bk: -values[k] for k, bk in enumerate(b)},
                 **{tk: -(values[k+1]-values[k]) for k, tk in enumerate(t)}}, 0)
        return y

    def solve(self):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                ii.append(i); jj.append(j); vv.append(v)
        a = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.array(self.obj), integrality=np.array(self.integrality),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(a, self.row_lb, self.row_ub),
                    options={"mip_rel_gap": 1e-9})


def build(epsilon):
    m = Model()
    domains = DATA["decision_variables"]["domains"]
    q = {}
    for name in WELLS:
        lo, hi = ([79.5, 79.5] if name == "INJECT1" else domains[name])
        q[name] = m.var("q." + name, lo, hi)
    m.row({q[n]: 1 for n in WELLS}, ub=DATA["decision_variables"]["capacity_requested"])
    Q = m.var("Q")
    m.eq({Q: 20, **{q[n]: -1 for n in WELLS}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    pwl = DATA["pwl_functions"]
    q_min = 79.5 + sum(domains[n][0] for n in WELLS if n != "INJECT1")
    r_min_bound = sum(DATA["realized_bounds"][n][0] for n in WELLS)
    assert pwl["Q2"]["nodes"][0] <= (q_min-600)/20+1e-9
    assert pwl["Q2"]["nodes"][-1] >= (DATA["decision_variables"]["capacity_requested"]-600)/20-1e-9
    assert pwl["Z2"]["nodes"][0] <= (r_min_bound-600)/20+1e-9
    assert pwl["Z2"]["nodes"][-1] >= (DATA["decision_variables"]["capacity_requested"]-600)/20-1e-9
    assert pwl["own2_INJECT3"]["nodes"][0] <= (domains["INJECT3"][0]-80)/20+1e-9
    assert pwl["own2_INJECT3"]["nodes"][-1] >= (domains["INJECT3"][1]-80)/20-1e-9
    own2 = m.pwl("own2_INJECT3", own3, **{k: pwl["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = m.pwl("Q2", Q, pwl["Q2"]["nodes"], pwl["Q2"]["values"])
    d, c, r, regime = {}, {}, {}, {}
    for name in WELLS:
        d[name] = m.var("deficit." + name)
        c[name] = m.var("clipped." + name, lb=0)
        r[name] = m.var("realized." + name)
        m.eq({r[name]: 1, q[name]: -1, c[name]: 1}, 0)
        cf = DATA["layer1_deficit_models"][name]
        expression = {d[name]: 1}
        for key, index in (("own", own3 if name == "INJECT3" else None),
                           ("Q", Q), ("own2", own2), ("Q2", Q2)):
            if key in cf:
                if key == "own" and name != "INJECT3":
                    # own_i=(q_i-80)/20, moved to the left side.
                    expression[q[name]] = expression.get(q[name], 0) - cf[key]/20
                else:
                    expression[index] = expression.get(index, 0) - cf[key]
        rhs = cf.get("intercept", 0)
        if "own" in cf and name != "INJECT3":
            rhs -= 4 * cf["own"]
        m.eq(expression, rhs)
        if cf:
            L, U = DATA["deficit_bounds"][name]
            assert L <= 0 <= U
            minimum_q = 79.5 if name == "INJECT1" else domains[name][0]
            assert U < minimum_q, "Upper clipping branch must be represented"
            b = m.var("regime." + name, binary=True)
            regime[name] = b
            # c = max(0,d). The supplied U<min q proves this equals clip(d,0,q).
            m.row({c[name]: 1, d[name]: -1}, lb=0)
            m.row({c[name]: 1, b: -U}, ub=0)
            m.row({c[name]: 1, d[name]: -1, b: -L}, ub=-L)
        else:
            m.eq({d[name]: 1}, 0)
            m.eq({c[name]: 1}, 0)
    Z = m.var("Z")
    m.eq({Z: 20, **{r[n]: -1 for n in WELLS}}, -600)
    Z2 = m.pwl("Z2", Z, pwl["Z2"]["nodes"], pwl["Z2"]["values"])
    fopt_cf = DATA["layer2"]["FOPT"]["coefficients"]
    FOPT = m.var("FOPT")
    terms = {FOPT: 1, Z2: -fopt_cf["Z2"]}
    for i, n in enumerate(WELLS, 1):
        beta = fopt_cf[f"r{i}"]
        terms[r[n]] = -beta/20
    m.eq(terms, fopt_cf["intercept"]-4*sum(fopt_cf[f"r{i}"] for i in range(1, 9)))
    fw = DATA["layer2"]["FWIT"]["coefficients"]
    # Positive beta permits an algebraically identical, well-scaled bound.
    m.row({Z: 1}, ub=(epsilon-fw["intercept"])/fw["Z"])
    m.obj[FOPT] = -1/100000
    return m, q, r, d, c, regime, FOPT, Z


def interpolate(x, spec):
    nodes, vals = spec["nodes"], spec["values"]
    if x < nodes[0]-1e-6 or x > nodes[-1]+1e-6:
        raise ValueError("PWL argument outside public nodes")
    for k in range(len(nodes)-1):
        if x <= nodes[k+1]+1e-9:
            t = (x-nodes[k])/(nodes[k+1]-nodes[k])
            return vals[k]+t*(vals[k+1]-vals[k])
    return vals[-1]


def evaluate(requested):
    q = requested
    Q = (sum(q.values())-600)/20
    specs = DATA["pwl_functions"]
    Q2 = interpolate(Q, specs["Q2"])
    own3 = (q["INJECT3"]-80)/20
    own2 = interpolate(own3, specs["own2_INJECT3"])
    realized, deficits = {}, {}
    for n in WELLS:
        cf = DATA["layer1_deficit_models"][n]
        own = (q[n]-80)/20
        d = (cf.get("intercept", 0) + cf.get("Q", 0)*Q
             + cf.get("own", 0)*own + cf.get("own2", 0)*own2
             + cf.get("Q2", 0)*Q2)
        deficits[n] = d
        realized[n] = q[n]-min(max(d, 0), q[n])
    Z = (sum(realized.values())-600)/20
    Z2 = interpolate(Z, specs["Z2"])
    f = DATA["layer2"]["FOPT"]["coefficients"]
    FOPT = f["intercept"]+sum(f[f"r{i}"]*(realized[n]-80)/20 for i,n in enumerate(WELLS,1))+f["Z2"]*Z2
    fw = DATA["layer2"]["FWIT"]["coefficients"]
    FWIT = fw["intercept"]+fw["Z"]*Z
    return realized, deficits, FOPT, FWIT


def run(epsilon):
    if not math.isfinite(epsilon):
        raise ValueError("epsilon must be finite")
    m, q, r, d, c, regime, FOPT, Z = build(epsilon)
    sol = m.solve()
    status = {0: "optimal", 1: "limit", 2: "infeasible", 3: "unbounded", 4: "error"}.get(sol.status, "error")
    result = {"status": status, "epsilon_FWIT": epsilon, "requested": None,
              "realized": None, "R": None, "FOPT": None, "FWIT": None,
              "solver_gap": float(sol.mip_gap) if getattr(sol, "mip_gap", None) is not None else None,
              "regimes": None}
    if sol.x is not None:
        requested = {n: float(sol.x[q[n]]) for n in WELLS}
        realized, deficits, fopt, fwit = evaluate(requested)
        model_r_error = max(abs(realized[n]-sol.x[r[n]]) for n in WELLS)
        model_f_error = abs(fopt-sol.x[FOPT])
        if model_r_error > 1e-5 or model_f_error > 1e-4 or fwit > epsilon+1e-5:
            raise RuntimeError(f"Independent evaluation failed: r={model_r_error}, FOPT={model_f_error}, FWIT={fwit}")
        result.update(requested=requested, realized=realized, R=sum(realized.values()),
                      FOPT=fopt, FWIT=fwit,
                      regimes={n: int(round(sol.x[b])) for n,b in regime.items()})
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        result = run(args.epsilon)
    except Exception as exc:
        result = {"status": "error", "epsilon_FWIT": args.epsilon if math.isfinite(args.epsilon) else None,
                  "requested": None, "realized": None, "R": None,
                  "FOPT": None, "FWIT": None, "solver_gap": None,
                  "regimes": None, "error": str(exc)}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print(json.dumps({"status": result["status"], "output": str(args.output)}))


if __name__ == "__main__":
    main()
