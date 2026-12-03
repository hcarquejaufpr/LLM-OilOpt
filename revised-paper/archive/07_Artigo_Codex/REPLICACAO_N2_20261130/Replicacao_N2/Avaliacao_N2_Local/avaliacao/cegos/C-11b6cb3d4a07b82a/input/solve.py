#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 problem and its experimental extension."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix


SOURCE = Path(__file__).resolve().parent / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer, self.obj = [], [], [], [], []
        self.rows = []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False, cost=0.0):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        self.obj.append(cost)
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append((terms, lo, hi))

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, label, argument, data):
        """One selected segment and its local coordinate; endpoints may be shared."""
        x, v = data["nodes"], data["values"]
        out = self.var(label)
        selectors, positions = [], []
        for j in range(len(x) - 1):
            b = self.var(f"{label}.segment{j}", binary=True)
            t = self.var(f"{label}.position{j}", lo=0)
            selectors.append(b)
            positions.append(t)
            self.row({t: 1, b: -1}, hi=0)
        self.eq({b: 1 for b in selectors}, 1)
        self.eq({argument: 1, **{b: -x[j] for j, b in enumerate(selectors)},
                 **{t: -(x[j+1]-x[j]) for j, t in enumerate(positions)}}, 0)
        self.eq({out: 1, **{b: -v[j] for j, b in enumerate(selectors)},
                 **{t: -(v[j+1]-v[j]) for j, t in enumerate(positions)}}, 0)
        return out

    def solve(self):
        a = lil_matrix((len(self.rows), len(self.names)), dtype=float)
        lows, highs = [], []
        for i, (terms, lo, hi) in enumerate(self.rows):
            for j, value in terms.items():
                a[i, j] = value
            lows.append(lo)
            highs.append(hi)
        result = milp(np.array(self.obj), integrality=np.array(self.integer),
                      bounds=Bounds(self.lower, self.upper),
                      constraints=LinearConstraint(a.tocsr(), lows, highs),
                      options={"mip_rel_gap": 1e-9, "time_limit": 120})
        return result


def build(data, epsilon):
    m = Model()
    wells = data["wells"]
    q, r, d, clipped = {}, {}, {}, {}
    fixed = data["decision_variables"]["fixed"]
    domains = data["decision_variables"]["domains"]
    for well in wells:
        lo, hi = [fixed[well]] * 2 if well in fixed else domains[well]
        q[well] = m.var("q." + well, lo, hi)
        r[well] = m.var("r." + well)
        d[well] = m.var("deficit." + well)
        clipped[well] = m.var("clip." + well, lo=0)
        m.eq({r[well]: 1, q[well]: -1, clipped[well]: 1}, 0)
    m.row({q[w]: 1 for w in wells}, hi=data["decision_variables"]["capacity_requested"])

    Q = m.var("Q")
    Z = m.var("Z")
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    m.eq({Z: 20, **{r[w]: -1 for w in wells}}, -600)
    own3 = m.var("own.INJECT3")
    m.eq({own3: 20, q["INJECT3"]: -1}, -80)
    own2 = m.pwl("own2.INJECT3", own3, data["pwl_functions"]["own2_INJECT3"])
    Q2 = m.pwl("Q2", Q, data["pwl_functions"]["Q2"])
    Z2 = m.pwl("Z2", Z, data["pwl_functions"]["Z2"])

    for well in wells:
        c = data["layer1_deficit_models"][well]
        terms = {d[well]: 1}
        for key, idx in [("Q", Q), ("own", own3 if well == "INJECT3" else None),
                         ("own2", own2), ("Q2", Q2)]:
            if key in c:
                if key == "own" and well != "INJECT3":
                    own = m.var("own." + well)
                    m.eq({own: 20, q[well]: -1}, -80)
                    idx = own
                terms[idx] = -c[key]
        m.eq(terms, c.get("intercept", 0))
        # The supplied interval is used only to form valid M constants.
        low, high = data["deficit_bounds"][well]
        low -= 1e-7
        high += 1e-7
        active = m.var("positive_deficit." + well, binary=True)
        m.row({clipped[well]: 1, d[well]: -1}, lo=0)
        m.row({clipped[well]: 1, active: -max(0, high)}, hi=0)
        m.row({clipped[well]: 1, d[well]: -1, active: -min(0, low)}, hi=-min(0, low))

    fopt = m.var("FOPT", cost=-1)
    fc = data["layer2"]["FOPT"]["coefficients"]
    terms = {fopt: 1, Z2: -fc["Z2"]}
    for i, well in enumerate(wells, 1):
        terms[r[well]] = -fc[f"r{i}"] / 20
    m.eq(terms, fc["intercept"] - sum(fc[f"r{i}"] * 4 for i in range(1, 9)))
    fwit = m.var("FWIT")
    wc = data["layer2"]["FWIT"]["coefficients"]
    m.eq({fwit: 1, Z: -wc["Z"]}, wc["intercept"])
    m.row({fwit: 1}, hi=epsilon)

    regime = {}
    ext = data.get("experimental_extension")
    if ext:
        threshold = ext["regime_threshold"]
        for well in ext["wells"]:
            lo, hi = domains[well]
            y = m.var("regime." + well, binary=True)
            regime[well] = y
            m.row({q[well]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[well]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({regime[w]: 1 for w in ext["wells"]}, hi=ext["max_high_regimes"])
        m.row({q[w]: 1 for w in ext["wells"]}, hi=ext["group_capacity"])
    return m, q, r, regime, fopt, fwit


def interpolate(x, spec):
    nodes, values = spec["nodes"], spec["values"]
    for j in range(len(nodes)-1):
        if nodes[j]-1e-8 <= x <= nodes[j+1]+1e-8:
            return values[j] + (x-nodes[j])*(values[j+1]-values[j])/(nodes[j+1]-nodes[j])
    raise ValueError("PWL argument outside public nodes")


def verify(data, requested, realized, fopt, fwit, epsilon, regimes):
    wells = data["wells"]
    Q = (sum(requested.values())-600)/20
    own3 = (requested["INJECT3"]-80)/20
    specs = data["pwl_functions"]
    own2 = interpolate(own3, specs["own2_INJECT3"])
    Q2 = interpolate(Q, specs["Q2"])
    errors = {}
    for w in wells:
        c = data["layer1_deficit_models"][w]
        own = (requested[w]-80)/20
        deficit = sum(c.get(k, 0)*v for k, v in
                      [("intercept", 1), ("own", own), ("Q", Q), ("own2", own2), ("Q2", Q2)])
        expected = requested[w]-min(max(deficit, 0), requested[w])
        errors[w] = abs(realized[w]-expected)
    Z = (sum(realized.values())-600)/20
    Z2 = interpolate(Z, specs["Z2"])
    fc = data["layer2"]["FOPT"]["coefficients"]
    expected_fopt = fc["intercept"]+sum(fc[f"r{i}"]*(realized[w]-80)/20
                                          for i, w in enumerate(wells, 1))+fc["Z2"]*Z2
    wc = data["layer2"]["FWIT"]["coefficients"]
    expected_fwit = wc["intercept"]+wc["Z"]*Z
    assert max(errors.values()) < 1e-4, errors
    assert abs(fopt-expected_fopt) < 1e-4
    assert abs(fwit-expected_fwit) < 1e-4
    assert fwit <= epsilon+1e-5
    assert sum(requested.values()) <= data["decision_variables"]["capacity_requested"]+1e-6
    ext = data.get("experimental_extension")
    if ext:
        assert sum(regimes.values()) <= ext["max_high_regimes"]
        assert sum(requested[w] for w in ext["wells"]) <= ext["group_capacity"]+1e-6
        for w, y in regimes.items():
            assert requested[w] <= ext["regime_threshold"]+1e-6 if y == 0 else requested[w] >= ext["regime_threshold"]-1e-6
    return max(errors.values())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epsilon", type=float, required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error("epsilon must be finite")
    data = json.loads(SOURCE.read_text())
    m, q, r, regime, fopt, fwit = build(data, args.epsilon)
    res = m.solve()
    status = {0: "optimal", 1: "limit_reached", 2: "infeasible", 3: "unbounded", 4: "solver_error"}.get(res.status, "solver_error")
    output = {"status": status, "epsilon_FWIT": args.epsilon,
              "requested": None, "realized": None, "R": None,
              "FOPT": None, "FWIT": None, "solver_gap": None}
    if res.x is not None:
        requested = {w: float(res.x[k]) for w, k in q.items()}
        realized = {w: float(res.x[k]) for w, k in r.items()}
        regimes = {w: int(round(res.x[k])) for w, k in regime.items()}
        output.update(requested=requested, realized=realized, R=sum(realized.values()),
                      FOPT=float(res.x[fopt]), FWIT=float(res.x[fwit]),
                      solver_gap=float(res.mip_gap))
        if regime:
            output["regimes"] = regimes
        verify(data, requested, realized, output["FOPT"], output["FWIT"], args.epsilon, regimes)
    elif regime:
        output["regimes"] = None
    Path(args.output).write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    if status not in ("optimal", "infeasible"):
        raise SystemExit(f"MILP status: {status}: {res.message}")


if __name__ == "__main__":
    main()
