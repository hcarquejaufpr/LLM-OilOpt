#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 v3 model."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer, self.cost = [], [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lb=-np.inf, ub=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lb)
        self.upper.append(1 if binary else ub)
        self.integer.append(int(binary))
        self.cost.append(0.)
        return k

    def row(self, terms, lb=-np.inf, ub=np.inf):
        self.rows.append({k: float(v) for k, v in terms.items() if v})
        self.row_lb.append(lb)
        self.row_ub.append(ub)

    def eq(self, terms, value=0.):
        self.row(terms, value, value)

    def pwl(self, name, x, table):
        """One selected closed segment; interpolation is linear inside it."""
        xs, ys = table['nodes'], table['values']
        n = len(xs)-1
        b = [self.var(f'{name}_segment_{j}', binary=True) for j in range(n)]
        t = [self.var(f'{name}_fraction_{j}', lb=0, ub=1) for j in range(n)]
        y = self.var(name)
        self.eq({v: 1 for v in b}, 1)
        for j in range(n):
            self.row({t[j]: 1, b[j]: -1}, ub=0)
        xeq = {x: 1}
        yeq = {y: 1}
        for j in range(n):
            xeq[b[j]] = -xs[j]
            xeq[t[j]] = -(xs[j+1]-xs[j])
            yeq[b[j]] = -ys[j]
            yeq[t[j]] = -(ys[j+1]-ys[j])
        self.eq(xeq)
        self.eq(yeq)
        return y

    def solve(self):
        ri, ci, data = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                ri.append(i); ci.append(j); data.append(value)
        a = coo_matrix((data, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.array(self.cost), integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(a, self.row_lb, self.row_ub),
                    options={'mip_rel_gap': 1e-9})


def build(p, epsilon):
    m = Model()
    wells = p['wells']
    fixed = p['decision_variables']['fixed']
    domains = p['decision_variables']['domains']
    q = {}
    for w in wells:
        lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
        q[w] = m.var('q_'+w, lo, hi)
    m.row({v: 1 for v in q.values()}, ub=p['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own = {}
    for w in wells:
        own[w] = m.var('own_'+w)
        m.eq({own[w]: 20, q[w]: -1}, -80)
    own2 = m.pwl('own2_INJECT3', own['INJECT3'], p['pwl_functions']['own2_INJECT3'])
    Q2 = m.pwl('Q2', Q, p['pwl_functions']['Q2'])
    r = {}
    for w in wells:
        co = p['layer1_deficit_models'][w]
        d = m.var('deficit_'+w)
        expr = {d: 1}
        for feature, var in [('own', own[w]), ('Q', Q), ('own2', own2), ('Q2', Q2)]:
            if feature in co:
                expr[var] = expr.get(var, 0) - co[feature]
        m.eq(expr, co.get('intercept', 0))
        r[w] = m.var('r_'+w)
        if not co:
            m.eq({r[w]: 1, q[w]: -1})
            continue
        # Public deficit upper bounds are below the corresponding q lower bounds.
        # Thus clip(d,0,q) = max(d,0) throughout the public domain.
        L, U = p['deficit_bounds'][w]
        qmin = fixed[w] if w in fixed else domains[w][0]
        if not (L <= 0 <= U and U < qmin):
            raise ValueError(f'Invalid public Big-M bounds for {w}')
        h = m.var('positive_deficit_'+w, lb=0)
        b = m.var('positive_regime_'+w, binary=True)
        m.row({h: 1, d: -1}, lb=0)
        m.row({h: 1, d: -1, b: -L}, ub=-L)
        m.row({h: 1, b: -U}, ub=0)
        m.eq({r[w]: 1, q[w]: -1, h: 1})
    R = m.var('R')
    m.eq({R: 1, **{v: -1 for v in r.values()}})
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl('Z2', Z, p['pwl_functions']['Z2'])
    fc = p['layer2']['FOPT']['coefficients']
    fopt = m.var('FOPT')
    fexpr = {fopt: 1, Z2: -fc['Z2']}
    for i, w in enumerate(wells, 1):
        fexpr[r[w]] = -fc[f'r{i}']/20
    m.eq(fexpr, fc['intercept']-sum(fc[f'r{i}']*4 for i in range(1, 9)))
    m.cost[fopt] = -1
    wc = p['layer2']['FWIT']['coefficients']
    fwit = m.var('FWIT')
    m.eq({fwit: 1, Z: -wc['Z']}, wc['intercept'])
    m.row({fwit: 1}, ub=epsilon)
    regimes = {}
    if 'experimental_extension' in p:
        e = p['experimental_extension']
        m.row({q[w]: 1 for w in e['wells']}, ub=e['group_capacity'])
        for w in e['wells']:
            y = m.var('regime_'+w, binary=True)
            regimes[w] = y
            threshold = e['regime_threshold']
            lo, hi = domains[w]
            # q <= T+(hi-T)y; q >= lo+(T-lo)y.
            m.row({q[w]: 1, y: -(hi-threshold)}, ub=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lb=lo)
        m.row({v: 1 for v in regimes.values()}, ub=e['max_high_regimes'])
    return m, q, r, R, fopt, fwit, regimes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--epsilon', type=float, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error('epsilon must be finite')
    p = json.loads(PUBLIC.read_text())
    m, q, r, R, fopt, fwit, regimes = build(p, args.epsilon)
    result = m.solve()
    if result.x is None or result.status != 0:
        raise RuntimeError(f'MILP failed: {result.message}')
    x = result.x
    out = {'status': 'optimal', 'epsilon_FWIT': args.epsilon,
           'requested': {w: float(x[k]) for w, k in q.items()},
           'realized': {w: float(x[k]) for w, k in r.items()},
           'R': float(x[R]), 'FOPT': float(x[fopt]), 'FWIT': float(x[fwit]),
           'solver_gap': float(result.mip_gap)}
    if regimes:
        out['regimes'] = {w: int(round(x[k])) for w, k in regimes.items()}
    args.output.write_text(json.dumps(out, indent=2)+'\n')


if __name__ == '__main__':
    main()
