#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 problem (SciPy/HiGHS)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

ROOT = Path(__file__).resolve().parent


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer, self.cost = [], [], [], [], []
        self.rows, self.low, self.high = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False, cost=0):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(lo)
        self.ub.append(hi)
        self.integer.append(int(binary))
        self.cost.append(cost)
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({k: v for k, v in terms.items() if v != 0})
        self.low.append(lo)
        self.high.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def solve(self):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                rr.append(i)
                cc.append(j)
                vv.append(value)
        mat = coo_array((np.array(vv, dtype=float),
                         (np.array(rr, dtype=np.int32), np.array(cc, dtype=np.int32))),
                        shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.array(self.cost), integrality=np.array(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(mat, self.low, self.high),
                    options={'mip_rel_gap': 1e-9, 'time_limit': 100})


def pwl(model, name, arg, data):
    """Multiple-choice exact graph: one active interval and its local coordinate."""
    xs, ys = data['nodes'], data['values']
    n = len(xs) - 1
    z = model.var(name)
    active = [model.var(f'{name}_segment_{j}', 0, 1, True) for j in range(n)]
    fraction = [model.var(f'{name}_fraction_{j}', 0, 1) for j in range(n)]
    model.eq({j: 1 for j in active}, 1)
    for b, t in zip(active, fraction):
        model.row({t: 1, b: -1}, hi=0)
    xrow = {arg: 1}
    yrow = {z: 1}
    for j in range(n):
        xrow[active[j]] = -xs[j]
        xrow[fraction[j]] = -(xs[j + 1] - xs[j])
        yrow[active[j]] = -ys[j]
        yrow[fraction[j]] = -(ys[j + 1] - ys[j])
    model.eq(xrow, 0)
    model.eq(yrow, 0)
    return z


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    p = json.loads((ROOT / 'shared/problema_p2_public.json').read_text())
    wells = p['wells']
    m = Model()
    domains = p['decision_variables']['domains']
    fixed = p['decision_variables']['fixed']
    q = {w: m.var('q_' + w, *(fixed[w], fixed[w]) if w in fixed else domains[w])
         for w in wells}
    m.row({v: 1 for v in q.values()}, hi=p['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var('own_INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    f = p['pwl_functions']
    own2 = pwl(m, 'own2_INJECT3', own3, f['own2_INJECT3'])
    Q2 = pwl(m, 'Q2', Q, f['Q2'])
    r = {}
    for w in wells:
        spec = p['layer1_deficit_models'][w]
        if not spec:
            r[w] = q[w]
            continue
        d = m.var('deficit_' + w)
        terms = {d: 1, q[w]: -spec.get('own', 0) / 20,
                 Q: -spec.get('Q', 0)}
        if w == 'INJECT3':
            terms[own2] = -spec['own2']
            terms[Q2] = -spec['Q2']
        m.eq(terms, spec.get('intercept', 0) - 4 * spec.get('own', 0))
        L, U = p['deficit_bounds'][w]
        # Valid auxiliary bounds imply d < q for every feasible point.
        assert U < (fixed[w] if w in fixed else domains[w][0])
        c = m.var('clipped_' + w, 0, max(U, 0))
        b = m.var('positive_deficit_' + w, 0, 1, True)
        m.row({c: 1, d: -1}, lo=0)
        m.row({c: 1, d: -1, b: -L}, hi=-L)
        m.row({c: 1, b: -U}, hi=0)
        r[w] = m.var('r_' + w)
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)
    Z = m.var('Z')
    m.eq({Z: 20, **{v: -1 for v in r.values()}}, -600)
    Z2 = pwl(m, 'Z2', Z, f['Z2'])
    fc = p['layer2']['FOPT']['coefficients']
    for i, w in enumerate(wells, 1):
        m.cost[r[w]] -= fc[f'r{i}'] / 20
    m.cost[Z2] -= fc['Z2']
    fw = p['layer2']['FWIT']['coefficients']
    m.row({Z: fw['Z']}, hi=args.epsilon - fw['intercept'])
    regimes = {}
    if 'experimental_extension' in p:
        ext = p['experimental_extension']
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            y = m.var('regime_' + w, 0, 1, True)
            lo, hi = domains[w]
            m.row({q[w]: 1, y: -(hi - threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold - lo)}, lo=lo)
            regimes[w] = y
        m.row({v: 1 for v in regimes.values()}, hi=ext['max_high_regimes'])
        m.row({q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])
    result = m.solve()
    out = {'status': {0: 'optimal', 1: 'limit', 2: 'infeasible', 3: 'unbounded',
                      4: 'error'}.get(result.status, 'error'),
           'epsilon_FWIT': args.epsilon, 'requested': None, 'realized': None,
           'R': None, 'FOPT': None, 'FWIT': None,
           'solver_gap': float(result.mip_gap) if getattr(result, 'mip_gap', None) is not None else None}
    if result.x is not None:
        x = result.x
        out['requested'] = {w: float(x[q[w]]) for w in wells}
        out['realized'] = {w: float(x[r[w]]) for w in wells}
        out['R'] = sum(out['realized'].values())
        out['FOPT'] = (fc['intercept'] +
                       sum(fc[f'r{i}'] * (out['realized'][w] - 80) / 20
                           for i, w in enumerate(wells, 1)) + fc['Z2'] * x[Z2])
        out['FWIT'] = fw['intercept'] + fw['Z'] * (out['R'] - 600) / 20
        if regimes:
            out['regimes'] = {w: int(round(x[v])) for w, v in regimes.items()}
    args.output.write_text(json.dumps(out, indent=2) + '\n')


if __name__ == '__main__':
    main()
