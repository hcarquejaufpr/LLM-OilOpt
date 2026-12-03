#!/usr/bin/env python3
"""Exact graph MILP for the public P2 instance (SciPy/HiGHS)."""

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
        self.names, self.lb, self.ub, self.integrality, self.rows = [], [], [], [], []

    def var(self, name, lb=-np.inf, ub=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lb)
        self.ub.append(1.0 if binary else ub)
        self.integrality.append(1 if binary else 0)
        return k

    def row(self, terms, lb=-np.inf, ub=np.inf):
        # Terms are index -> coefficient. Duplicate indices are combined by callers.
        self.rows.append((dict(terms), lb, ub))

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, argument, nodes, values):
        """Exact graph of continuous linear interpolation, with no extrapolation."""
        assert len(nodes) == len(values) and len(nodes) >= 2
        assert all(a < b for a, b in zip(nodes, nodes[1:]))
        y = self.var(name)
        lam = [self.var(f"{name}_lambda_{j}", 0, 1) for j in range(len(nodes))]
        seg = [self.var(f"{name}_segment_{j}", binary=True) for j in range(len(nodes)-1)]
        self.eq({j: 1 for j in lam}, 1)
        self.eq({j: 1 for j in seg}, 1)
        self.eq({argument: 1, **{j: -v for j, v in zip(lam, nodes)}}, 0)
        self.eq({y: 1, **{j: -v for j, v in zip(lam, values)}}, 0)
        for j, l in enumerate(lam):
            terms = {l: 1}
            if j > 0:
                terms[seg[j-1]] = -1
            if j < len(seg):
                terms[seg[j]] = -1
            self.row(terms, ub=0)
        return y

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for k, (terms, _, _) in enumerate(self.rows):
            for j, v in terms.items():
                if v:
                    rr.append(k); cc.append(j); vv.append(v)
        A = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -0.001  # maximize FOPT, scaled for numerical conditioning
        return milp(c, integrality=np.array(self.integrality),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(A,
                        [r[1] for r in self.rows], [r[2] for r in self.rows]),
                    options={"mip_rel_gap": 1e-9})


def build(epsilon):
    m = Model()
    domains = DATA["decision_variables"]["domains"]
    q = {}
    for name in WELLS:
        if name in DATA["decision_variables"]["fixed"]:
            v = DATA["decision_variables"]["fixed"][name]
            q[name] = m.var("q_" + name, v, v)
        else:
            lo, hi = domains[name]
            q[name] = m.var("q_" + name, lo, hi)
    m.row({j: 1 for j in q.values()}, ub=DATA["decision_variables"]["capacity_requested"])

    ext = DATA["experimental_extension"]
    regimes = {}
    for name in ext["wells"]:
        y = regimes[name] = m.var("regime_" + name, binary=True)
        lo, hi = domains[name]
        t = ext["regime_threshold"]
        m.row({q[name]: 1, y: -(hi-t)}, ub=t)
        m.row({q[name]: 1, y: -(t-lo)}, lb=lo)
    m.row({q[name]: 1 for name in ext["wells"]}, ub=ext["group_capacity"])
    m.row({j: 1 for j in regimes.values()}, ub=ext["max_high_regimes"])

    Q = m.var("Q")
    m.eq({Q: 20, **{j: -1 for j in q.values()}}, -600)
    own3 = m.var("own_INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    pwl = DATA["pwl_functions"]
    own3sq = m.pwl("own2_INJECT3", own3, **{k: pwl["own2_INJECT3"][k] for k in ("nodes", "values")})
    Qsq = m.pwl("Q2", Q, **{k: pwl["Q2"][k] for k in ("nodes", "values")})

    r = {}
    for name in WELLS:
        coeff = DATA["layer1_deficit_models"][name]
        if not coeff:
            r[name] = q[name]
            continue
        d = m.var("deficit_" + name)
        terms = {d: 1}
        if "own" in coeff:
            terms[q[name]] = terms.get(q[name], 0) - coeff["own"]/20
        if "Q" in coeff:
            terms[Q] = terms.get(Q, 0) - coeff["Q"]
        if "own2" in coeff:
            terms[own3sq] = -coeff["own2"]
        if "Q2" in coeff:
            terms[Qsq] = -coeff["Q2"]
        m.eq(terms, coeff.get("intercept", 0) - coeff.get("own", 0)*4)

        # Public bounds are used only to choose valid disjunctive constants.
        dlo, dhi = DATA["deficit_bounds"][name]
        minus_M = max(0, -math.floor(dlo-1))
        plus_M = max(0, math.ceil(dhi+1))
        t = m.var("positive_deficit_" + name, lb=0)
        b = m.var("positive_branch_" + name, binary=True)
        m.row({t: 1, d: -1}, lb=0)
        m.row({t: 1, d: -1, b: minus_M}, ub=minus_M)
        m.row({t: 1, b: -plus_M}, ub=0)
        r[name] = m.var("r_" + name)
        m.eq({r[name]: 1, q[name]: -1, t: 1}, 0)

    R = m.var("R")
    m.eq({R: 1, **{j: -1 for j in r.values()}}, 0)
    Z = m.var("Z")
    m.eq({Z: 20, R: -1}, -600)
    Zsq = m.pwl("Z2", Z, **{k: pwl["Z2"][k] for k in ("nodes", "values")})

    fopt = m.var("FOPT")
    c = DATA["layer2"]["FOPT"]["coefficients"]
    terms = {fopt: 1, Zsq: -c["Z2"]}
    for i, name in enumerate(WELLS, 1):
        terms[r[name]] = terms.get(r[name], 0) - c[f"r{i}"]/20
    m.eq(terms, c["intercept"]-sum(c[f"r{i}"]*4 for i in range(1, 9)))

    fwit = m.var("FWIT")
    c2 = DATA["layer2"]["FWIT"]["coefficients"]
    m.eq({fwit: 1, Z: -c2["Z"]}, c2["intercept"])
    m.row({fwit: 1}, ub=epsilon)
    return m, q, r, R, fopt, fwit, regimes


def interpolate(x, nodes, values):
    for k in range(len(nodes)-1):
        if nodes[k]-1e-7 <= x <= nodes[k+1]+1e-7:
            alpha = (x-nodes[k])/(nodes[k+1]-nodes[k])
            return values[k] + alpha*(values[k+1]-values[k])
    raise ValueError(f"PWL argument {x} outside nodes")


def check_solution(out, epsilon):
    """Recompute the published functions independently of the MILP variables."""
    q, r = out["requested"], out["realized"]
    Q = (sum(q.values())-600)/20
    p = DATA["pwl_functions"]
    own3sq = interpolate((q["INJECT3"]-80)/20, p["own2_INJECT3"]["nodes"], p["own2_INJECT3"]["values"])
    Qsq = interpolate(Q, p["Q2"]["nodes"], p["Q2"]["values"])
    for name in WELLS:
        c = DATA["layer1_deficit_models"][name]
        own = (q[name]-80)/20
        d = c.get("intercept", 0)+c.get("own", 0)*own+c.get("Q", 0)*Q+c.get("own2", 0)*own3sq+c.get("Q2", 0)*Qsq
        expected = q[name]-min(max(d, 0), q[name])
        assert abs(expected-r[name]) < 2e-5, (name, expected, r[name])
    R = sum(r.values())
    Z = (R-600)/20
    Zsq = interpolate(Z, p["Z2"]["nodes"], p["Z2"]["values"])
    c = DATA["layer2"]["FOPT"]["coefficients"]
    fopt = c["intercept"]+sum(c[f"r{i}"]*(r[name]-80)/20 for i,name in enumerate(WELLS,1))+c["Z2"]*Zsq
    c = DATA["layer2"]["FWIT"]["coefficients"]
    fwit = c["intercept"]+c["Z"]*Z
    assert abs(R-out["R"]) < 2e-5
    assert abs(fopt-out["FOPT"]) < 2e-4
    assert abs(fwit-out["FWIT"]) < 2e-4
    assert fwit <= epsilon+2e-4
    assert sum(q.values()) <= DATA["decision_variables"]["capacity_requested"]+1e-6
    ext = DATA["experimental_extension"]
    assert sum(q[n] for n in ext["wells"]) <= ext["group_capacity"]+1e-6
    assert sum(out["regimes"].values()) <= ext["max_high_regimes"]
    for n,y in out["regimes"].items():
        assert q[n] <= (ext["regime_threshold"] if y == 0 else DATA["decision_variables"]["domains"][n][1])+1e-6
        assert q[n] >= (ext["regime_threshold"] if y == 1 else DATA["decision_variables"]["domains"][n][0])-1e-6


def run(epsilon):
    result = dict(status="error", epsilon_FWIT=epsilon, requested=None,
                  realized=None, R=None, FOPT=None, FWIT=None, solver_gap=None,
                  regimes=None)
    try:
        if not math.isfinite(epsilon):
            raise ValueError("epsilon must be finite")
        m, q, r, R, fopt, fwit, regimes = build(epsilon)
        sol = m.solve(fopt)
        result["solver_gap"] = float(sol.mip_gap) if getattr(sol, "mip_gap", None) is not None else None
        if sol.status == 2:
            result["status"] = "infeasible"
        elif sol.status == 0 and sol.x is not None:
            x = sol.x
            result.update(status="optimal", requested={n: float(x[j]) for n,j in q.items()},
                          realized={n: float(x[j]) for n,j in r.items()}, R=float(x[R]),
                          FOPT=float(x[fopt]), FWIT=float(x[fwit]),
                          regimes={n: int(round(x[j])) for n,j in regimes.items()})
            check_solution(result, epsilon)
        else:
            result["status"] = "limit" if sol.status == 1 else "solver_error"
            result["message"] = str(sol.message)
    except Exception as exc:
        result["status"] = "error"
        result["message"] = f"{type(exc).__name__}: {exc}"
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.epsilon)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print(json.dumps({"status": result["status"], "FOPT": result["FOPT"], "solver_gap": result["solver_gap"]}))


if __name__ == "__main__":
    main()
