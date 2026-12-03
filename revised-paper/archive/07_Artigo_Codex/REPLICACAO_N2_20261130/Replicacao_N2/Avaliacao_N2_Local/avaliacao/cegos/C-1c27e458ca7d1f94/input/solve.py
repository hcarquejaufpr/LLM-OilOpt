#!/usr/bin/env python3
"""Exact MILP for the public P2 problem (SciPy/HiGHS, no external data)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


DATA = Path(__file__).resolve().parent / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.lb, self.ub = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def add(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({i: v for i, v in terms.items() if v})
        self.lb.append(lo)
        self.ub.append(hi)

    def eq(self, terms, value=0):
        self.add(terms, value, value)

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for k, row in enumerate(self.rows):
            for j, v in row.items():
                rr.append(k)
                cc.append(j)
                vv.append(v)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for j, value in objective.items():
            c[j] = value
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(a, self.lb, self.ub),
                    options={"mip_rel_gap": 1e-9})


def pwl(model, label, argument, nodes, values):
    """Convex-combination graph with one active adjacent segment."""
    n = len(nodes)
    lam = [model.var(f"{label}_lambda_{i}", 0, 1) for i in range(n)]
    seg = [model.var(f"{label}_segment_{i}", binary=True) for i in range(n - 1)]
    val = model.var(label)
    model.eq({j: 1 for j in lam}, 1)
    model.eq({j: 1 for j in seg}, 1)
    for i, j in enumerate(lam):
        row = {j: 1}
        if i:
            row[seg[i - 1]] = -1
        if i < n - 1:
            row[seg[i]] = -1
        model.add(row, hi=0)
    model.eq({argument: 1, **{j: -x for j, x in zip(lam, nodes)}})
    model.eq({val: 1, **{j: -y for j, y in zip(lam, values)}})
    return val


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    dom = data["decision_variables"]["domains"]
    q = {}
    for w in wells:
        if w in data["decision_variables"]["fixed"]:
            v = data["decision_variables"]["fixed"][w]
            q[w] = m.var(f"q_{w}", v, v)
        else:
            q[w] = m.var(f"q_{w}", *dom[w])
    m.add({j: 1 for j in q.values()}, hi=data["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    m.eq({Q: 20, **{j: -1 for j in q.values()}}, -600)
    own3 = m.var("own_INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    p = data["pwl_functions"]
    own2 = pwl(m, "own2_INJECT3", own3, **{k: p["own2_INJECT3"][k] for k in ("nodes", "values")})
    Q2 = pwl(m, "Q2", Q, **{k: p["Q2"][k] for k in ("nodes", "values")})

    r = {}
    for w in wells:
        d = m.var(f"deficit_{w}")
        coeff = data["layer1_deficit_models"][w]
        row = {d: 1}
        if "Q" in coeff:
            row[Q] = -coeff["Q"]
        if "own" in coeff:
            own = own3 if w == "INJECT3" else m.var(f"own_{w}")
            if w != "INJECT3":
                m.eq({own: 20, q[w]: -1}, -80)
            row[own] = -coeff["own"]
        if "own2" in coeff:
            row[own2] = -coeff["own2"]
        if "Q2" in coeff:
            row[Q2] = -coeff["Q2"]
        m.eq(row, coeff.get("intercept", 0))

        # t=max(d,0), c=min(t,q), r=q-c. Only auxiliary Big-M
        # inequalities are used; supplied deficit/r bounds are not imposed.
        dlo, dhi = data["deficit_bounds"][w]
        qlo, qhi = (data["decision_variables"]["fixed"][w],) * 2 if w in data["decision_variables"]["fixed"] else dom[w]
        t = m.var(f"positive_deficit_{w}")
        b = m.var(f"positive_branch_{w}", binary=True)
        m.add({t: 1}, lo=0)
        m.add({t: 1, d: -1}, lo=0)
        m.add({t: 1, d: -1, b: max(0, -dlo) + 1e-5}, hi=max(0, -dlo) + 1e-5)
        m.add({t: 1, b: -(max(0, dhi) + 1e-5)}, hi=0)
        c = m.var(f"clipped_deficit_{w}")
        k = m.var(f"below_requested_branch_{w}", binary=True)
        m.add({c: 1, t: -1}, hi=0)
        m.add({c: 1, q[w]: -1}, hi=0)
        ma = max(0, dhi - qlo) + 1e-5
        mb = qhi + 1e-5
        m.add({c: 1, t: -1, k: -ma}, lo=-ma)
        m.add({c: 1, q[w]: -1, k: mb}, lo=0)
        r[w] = m.var(f"r_{w}")
        m.eq({r[w]: 1, q[w]: -1, c: 1})

    Z = m.var("Z")
    m.eq({Z: 20, **{j: -1 for j in r.values()}}, -600)
    Z2 = pwl(m, "Z2", Z, **{k: p["Z2"][k] for k in ("nodes", "values")})
    fcoef = data["layer2"]["FOPT"]["coefficients"]
    fwcoef = data["layer2"]["FWIT"]["coefficients"]
    m.add({Z: fwcoef["Z"]}, hi=epsilon - fwcoef["intercept"])
    objective = {r[w]: -fcoef[f"r{i}"] / 20000 for i, w in enumerate(wells, 1)}
    objective[Z2] = -fcoef["Z2"] / 1000

    ext = data["experimental_extension"]
    regimes = {}
    for w in ext["wells"]:
        y = m.var(f"regime_{w}", binary=True)
        regimes[w] = y
        qlo, qhi = dom[w]
        h = ext["regime_threshold"]
        m.add({q[w]: 1, y: -(qhi - h)}, hi=h)
        m.add({q[w]: 1, y: -(h - qlo)}, lo=qlo)
    m.add({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    m.add({j: 1 for j in regimes.values()}, hi=ext["max_high_regimes"])
    return m, q, r, regimes, Z2, objective


def run(epsilon):
    data = json.loads(DATA.read_text())
    m, q, r, regimes, Z2, objective = build(data, epsilon)
    result = m.solve(objective)
    out = {"status": "optimal" if result.status == 0 else "infeasible" if result.status == 2 else "error",
           "epsilon_FWIT": epsilon, "requested": None, "realized": None,
           "R": None, "FOPT": None, "FWIT": None,
           "solver_gap": float(result.mip_gap) if getattr(result, "mip_gap", None) is not None else None,
           "regimes": None}
    if result.x is not None:
        x = result.x
        out["requested"] = {w: float(x[j]) for w, j in q.items()}
        out["realized"] = {w: float(x[j]) for w, j in r.items()}
        out["regimes"] = {w: int(round(x[j])) for w, j in regimes.items()}
        out["R"] = float(sum(x[j] for j in r.values()))
        fcoef = data["layer2"]["FOPT"]["coefficients"]
        out["FOPT"] = float(fcoef["intercept"] + sum(fcoef[f"r{i}"] * (x[r[w]] - 80) / 20 for i, w in enumerate(data["wells"], 1)) + fcoef["Z2"] * x[Z2])
        fw = data["layer2"]["FWIT"]["coefficients"]
        out["FWIT"] = float(fw["intercept"] + fw["Z"] * (out["R"] - 600) / 20)
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    try:
        out = run(args.epsilon)
    except Exception as exc:
        out = {"status": "error", "epsilon_FWIT": args.epsilon, "requested": None,
               "realized": None, "R": None, "FOPT": None, "FWIT": None,
               "solver_gap": None, "regimes": None, "error": str(exc)}
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    if out["status"] == "error":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
