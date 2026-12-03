#!/usr/bin/env python3
"""Exact mixed-integer linear encoding of the public P2 surrogate."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
PROBLEM = ROOT / 'shared' / 'problema_p2_public.json'


class MILP:
    def __init__(self):
        self.names, self.lower, self.upper, self.integrality = [], [], [], []
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integrality.append(int(binary))
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append(dict(terms))
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def eq(self, terms, value=0):
        self.row(terms, value, value)

    def le(self, terms, value):
        self.row(terms, hi=value)

    def ge(self, terms, value):
        self.row(terms, lo=value)

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for k, row in enumerate(self.rows):
            for j, value in row.items():
                if value:
                    ii.append(k); jj.append(j); vv.append(value)
        a = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1.0
        return milp(c, integrality=np.array(self.integrality),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(a, self.row_lower, self.row_upper),
                    options={'mip_rel_gap': 1e-9})


def pwl(m, name, x, table):
    """Adjacent convex-combination graph, including both end nodes."""
    nodes, values = table['nodes'], table['values']
    n = len(nodes)
    y = m.var(name)
    lam = [m.var(f'{name}_lambda_{j}', lo=0, hi=1) for j in range(n)]
    seg = [m.var(f'{name}_segment_{j}', binary=True) for j in range(n-1)]
    m.eq({j: 1 for j in lam}, 1)
    m.eq({j: 1 for j in seg}, 1)
    m.eq({x: 1, **{j: -nodes[k] for k, j in enumerate(lam)}})
    m.eq({y: 1, **{j: -values[k] for k, j in enumerate(lam)}})
    for k, j in enumerate(lam):
        terms = {j: 1}
        if k > 0:
            terms[seg[k-1]] = -1
        if k < n-1:
            terms[seg[k]] = -1
        m.le(terms, 0)
    return y


def build(p, epsilon):
    m = MILP()
    wells = p['wells']
    dv = p['decision_variables']
    # Validate table coverage from public domain/bounds data, without adding
    # any of these auxiliary bounds as optimization constraints.
    f = p['pwl_functions']
    q_min = sum(dv['fixed'].values()) + sum(v[0] for v in dv['domains'].values())
    r_min = sum(v[0] for v in p['realized_bounds'].values())
    arguments = {
        'own2_INJECT3': tuple((v-80)/20 for v in dv['domains']['INJECT3']),
        'Q2': ((q_min-600)/20, (dv['capacity_requested']-600)/20),
        'Z2': ((r_min-600)/20, (dv['capacity_requested']-600)/20),
    }
    for name, (lo, hi) in arguments.items():
        nodes = f[name]['nodes']
        if lo < nodes[0]-1e-8 or hi > nodes[-1]+1e-8:
            raise ValueError('PWL table does not cover public argument range: '+name)
    q, r = {}, {}
    for w in wells:
        if w in dv['fixed']:
            lo = hi = dv['fixed'][w]
        else:
            lo, hi = dv['domains'][w]
        q[w] = m.var('q_'+w, lo, hi)
        r[w] = m.var('r_'+w)
    m.le({q[w]: 1 for w in wells}, dv['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var('own_INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    own2 = pwl(m, 'own2_INJECT3', own3, f['own2_INJECT3'])
    Q2 = pwl(m, 'Q2', Q, f['Q2'])
    for w in wells:
        c = p['layer1_deficit_models'][w]
        if not c:
            m.eq({r[w]: 1, q[w]: -1})
            continue
        d = m.var('deficit_'+w)
        terms = {d: 1, q[w]: -c.get('own', 0)/20, Q: -c.get('Q', 0)}
        if w == 'INJECT3':
            terms[own2] = -c['own2']
            terms[Q2] = -c['Q2']
        m.eq(terms, c.get('intercept', 0)-c.get('own', 0)*4)
        L, U = p['deficit_bounds'][w]
        # All public U are below the corresponding minimum requested rate;
        # therefore clip(d,0,q) = max(d,0) throughout the feasible set.
        qmin = dv['fixed'].get(w, dv['domains'].get(w, [np.inf])[0])
        if not (L <= 0 <= U < qmin):
            raise ValueError('Public deficit bound does not prove the upper clip inactive: '+w)
        clip = m.var('clip_'+w, lo=0)
        active = m.var('positive_deficit_'+w, binary=True)
        m.ge({clip: 1, d: -1}, 0)
        m.le({clip: 1, active: -U}, 0)
        m.le({clip: 1, d: -1, active: -L}, -L)
        m.eq({r[w]: 1, q[w]: -1, clip: 1})
    R = m.var('R')
    m.eq({R: 1, **{r[w]: -1 for w in wells}})
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = pwl(m, 'Z2', Z, f['Z2'])
    fc = p['layer2']['FOPT']['coefficients']
    FOPT = m.var('FOPT')
    terms = {FOPT: 1, Z2: -fc['Z2']}
    for i, w in enumerate(wells, 1):
        terms[r[w]] = -fc[f'r{i}']/20
    m.eq(terms, fc['intercept']-4*sum(fc[f'r{i}'] for i in range(1, len(wells)+1)))
    fw = p['layer2']['FWIT']['coefficients']
    FWIT = m.var('FWIT')
    m.eq({FWIT: 1, Z: -fw['Z']}, fw['intercept'])
    m.le({FWIT: 1}, epsilon)
    regimes = {}
    if 'experimental_extension' in p:
        e = p['experimental_extension']
        threshold = e['regime_threshold']
        for w in e['wells']:
            lo, hi = dv['domains'][w]
            y = m.var('regime_'+w, binary=True)
            regimes[w] = y
            m.le({q[w]: 1, y: -(hi-threshold)}, threshold)
            m.ge({q[w]: 1, y: -(threshold-lo)}, lo)
        m.le({y: 1 for y in regimes.values()}, e['max_high_regimes'])
        m.le({q[w]: 1 for w in e['wells']}, e['group_capacity'])
    return m, {'q': q, 'r': r, 'R': R, 'FOPT': FOPT, 'FWIT': FWIT,
               'regimes': regimes}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--epsilon', type=float, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error('--epsilon must be finite')
    p = json.loads(PROBLEM.read_text())
    model, v = build(p, args.epsilon)
    result = model.solve(v['FOPT'])
    if result.x is None:
        out = {'status': 'infeasible' if result.status == 2 else 'solver_error',
               'epsilon_FWIT': args.epsilon, 'solver_gap': None,
               'message': result.message}
    else:
        x = result.x
        out = {'status': 'optimal' if result.status == 0 else 'feasible',
               'epsilon_FWIT': args.epsilon,
               'requested': {w: float(x[j]) for w, j in v['q'].items()},
               'realized': {w: float(x[j]) for w, j in v['r'].items()},
               'R': float(x[v['R']]), 'FOPT': float(x[v['FOPT']]),
               'FWIT': float(x[v['FWIT']]),
               'solver_gap': float(getattr(result, 'mip_gap', np.nan))}
        if v['regimes']:
            out['regimes'] = {w: int(round(x[j])) for w, j in v['regimes'].items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    if result.x is None:
        raise SystemExit(2)


if __name__ == '__main__':
    main()
