#!/usr/bin/env python3
"""Exact mixed-integer linear representation of the public P2 surrogate."""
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
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def le(self, terms, rhs):
        self.row(terms, hi=rhs)

    def arrays(self):
        rr, cc, vv = [], [], []
        for i, terms in enumerate(self.rows):
            for j, value in terms.items():
                rr.append(i)
                cc.append(j)
                vv.append(value)
        matrix = coo_array((np.asarray(vv, dtype=float),
                            (np.asarray(rr, dtype=np.int32), np.asarray(cc, dtype=np.int32))),
                           shape=(len(self.rows), len(self.names))).tocsr()
        return Bounds(self.lower, self.upper), LinearConstraint(matrix, self.row_lower, self.row_upper)


def pwl(model, name, arg, spec):
    """One active closed segment; interpolation endpoints may belong to either neighbor."""
    xs, ys = spec['nodes'], spec['values']
    value = model.var(name)
    segments = [model.var(f'{name}_segment_{j}', binary=True) for j in range(len(xs)-1)]
    fractions = [model.var(f'{name}_fraction_{j}', lo=0, hi=1) for j in range(len(xs)-1)]
    model.eq({s: 1 for s in segments}, 1)
    for t, s in zip(fractions, segments):
        model.le({t: 1, s: -1}, 0)
    xrow, yrow = {arg: 1}, {value: 1}
    for j, (s, t) in enumerate(zip(segments, fractions)):
        xrow[s] = -xs[j]
        xrow[t] = -(xs[j+1]-xs[j])
        yrow[s] = -ys[j]
        yrow[t] = -(ys[j+1]-ys[j])
    model.eq(xrow, 0)
    model.eq(yrow, 0)
    return value


def build(p, epsilon):
    m = Model()
    wells = p['wells']
    domain = p['decision_variables']
    q = {}
    for w in wells:
        if w in domain['fixed']:
            v = domain['fixed'][w]
            q[w] = m.var('q_'+w, v, v)
        else:
            q[w] = m.var('q_'+w, *domain['domains'][w])
    m.le({i: 1 for i in q.values()}, domain['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{i: -1 for i in q.values()}}, -600)
    own3 = m.var('own_INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    own2_3 = pwl(m, 'own2_INJECT3', own3, p['pwl_functions']['own2_INJECT3'])
    Q2 = pwl(m, 'Q2', Q, p['pwl_functions']['Q2'])

    r = {}
    for w in wells:
        d = m.var('deficit_'+w)
        c = m.var('clipped_deficit_'+w)
        r[w] = m.var('r_'+w)
        spec = p['layer1_deficit_models'][w]
        row = {d: 1, Q: -spec.get('Q', 0)}
        if spec.get('own'):
            row[q[w]] = -spec['own']/20
        if w == 'INJECT3':
            row[own2_3] = -spec['own2']
            row[Q2] = -spec['Q2']
        m.eq(row, spec.get('intercept', 0)-4*spec.get('own', 0))
        low, high = p['deficit_bounds'][w]
        if low == high == 0:
            m.eq({c: 1}, 0)
        else:
            b = m.var('deficit_positive_'+w, binary=True)
            # c=max(d,0). M values come only from supplied valid deficit bounds.
            m.row({c: 1, d: -1}, lo=0)
            m.row({c: 1}, lo=0)
            m.le({c: 1, b: -max(0, high)}, 0)
            m.le({c: 1, d: -1, b: -low}, -low)
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)

    R = m.var('R')
    m.eq({R: 1, **{i: -1 for i in r.values()}}, 0)
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = pwl(m, 'Z2', Z, p['pwl_functions']['Z2'])
    FOPT = m.var('FOPT')
    fc = p['layer2']['FOPT']['coefficients']
    frow = {FOPT: 1, Z2: -fc['Z2']}
    for k, w in enumerate(wells, 1):
        frow[r[w]] = -fc[f'r{k}']/20
    m.eq(frow, fc['intercept']-4*sum(fc[f'r{k}'] for k in range(1, len(wells)+1)))
    FWIT = m.var('FWIT')
    wc = p['layer2']['FWIT']['coefficients']
    m.eq({FWIT: 1, Z: -wc['Z']}, wc['intercept'])
    m.le({FWIT: 1}, epsilon)

    regimes = {}
    if 'experimental_extension' in p:
        e = p['experimental_extension']
        threshold = e['regime_threshold']
        for w in e['wells']:
            y = m.var('regime_'+w, binary=True)
            regimes[w] = y
            lo, hi = domain['domains'][w]
            # q <= t + (hi-t)y ; q >= lo + (t-lo)y
            m.le({q[w]: 1, y: -(hi-threshold)}, threshold)
            m.le({q[w]: -1, y: threshold-lo}, -lo)
        m.le({i: 1 for i in regimes.values()}, e['max_high_regimes'])
        m.le({q[w]: 1 for w in e['wells']}, e['group_capacity'])
    return m, q, r, R, FOPT, FWIT, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    p = json.loads((ROOT/'shared/problema_p2_public.json').read_text())
    m, q, r, R, FOPT, FWIT, regimes = build(p, args.epsilon)
    bounds, constraints = m.arrays()
    objective = np.zeros(len(m.names))
    objective[FOPT] = -1
    result = milp(objective, integrality=np.asarray(m.integer, dtype=np.int32),
                  bounds=bounds, constraints=constraints,
                  options={'mip_rel_gap': 1e-9, 'time_limit': 110})
    if result.status != 0 or result.x is None:
        raise RuntimeError(f'MILP did not reach optimality: status={result.status}, {result.message}')
    x = result.x
    out = {'status': 'optimal', 'epsilon_FWIT': args.epsilon,
           'requested': {w: float(x[i]) for w, i in q.items()},
           'realized': {w: float(x[i]) for w, i in r.items()},
           'R': float(x[R]), 'FOPT': float(x[FOPT]), 'FWIT': float(x[FWIT]),
           'solver_gap': float(result.mip_gap)}
    if regimes:
        out['regimes'] = {w: int(round(x[i])) for w, i in regimes.items()}
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
