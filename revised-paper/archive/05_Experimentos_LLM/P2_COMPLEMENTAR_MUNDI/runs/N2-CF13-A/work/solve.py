#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 instance."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / 'shared' / 'problema_p2_public.json').read_text())
WELLS = DATA['wells']


class Model:
    def __init__(self):
        self.names, self.lo, self.hi, self.integer = [], [], [], []
        self.rows, self.row_lo, self.row_hi, self.tags = [], [], [], []
        self.obj = {}

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        j = len(self.names)
        self.names.append(name)
        self.lo.append(float(lo))
        self.hi.append(float(hi))
        self.integer.append(int(binary))
        return j

    def row(self, terms, lo=-np.inf, hi=np.inf, tag=''):
        self.rows.append({int(k): float(v) for k, v in terms.items() if v})
        self.row_lo.append(float(lo))
        self.row_hi.append(float(hi))
        self.tags.append(tag)

    def eq(self, terms, rhs, tag=''):
        self.row(terms, rhs, rhs, tag)

    def le(self, terms, rhs, tag=''):
        self.row(terms, hi=rhs, tag=tag)

    def ge(self, terms, rhs, tag=''):
        self.row(terms, lo=rhs, tag=tag)

    def pwl(self, name, x, nodes, values):
        n = len(nodes)
        assert n == len(values) and n >= 2
        y = self.var(name, min(values), max(values))
        lam = [self.var(f'{name}.lambda.{j}', 0, 1) for j in range(n)]
        seg = [self.var(f'{name}.segment.{j}', 0, 1, True) for j in range(n-1)]
        self.eq({j: 1 for j in lam}, 1, f'{name}: convex weights')
        self.eq({j: 1 for j in seg}, 1, f'{name}: one segment')
        self.eq({x: 1, **{j: -v for j, v in zip(lam, nodes)}}, 0, f'{name}: argument')
        self.eq({y: 1, **{j: -v for j, v in zip(lam, values)}}, 0, f'{name}: value')
        for j, lj in enumerate(lam):
            terms = {lj: 1}
            if j > 0:
                terms[seg[j-1]] = -1
            if j < n-1:
                terms[seg[j]] = -1
            self.le(terms, 0, f'{name}: adjacency {j}')
        return y

    def matrix(self):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                ii.append(i); jj.append(j); vv.append(v)
        return coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()

    def export(self, experimental):
        def num(v):
            return None if not math.isfinite(v) else v
        return {
            'schema': 'p2-exact-milp-v1', 'source': 'shared/problema_p2_public.json',
            'experimental': experimental, 'sense': 'maximize',
            'objective': {self.names[j]: v for j, v in self.obj.items()},
            'variables': [{'name': name, 'lower': num(self.lo[j]), 'upper': num(self.hi[j]),
                           'binary': bool(self.integer[j])} for j, name in enumerate(self.names)],
            'constraints': [{'tag': tag, 'lower': num(l), 'upper': num(u),
                             'coefficients': {self.names[j]: v for j, v in row.items()}}
                            for tag, l, u, row in zip(self.tags, self.row_lo, self.row_hi, self.rows)],
            'epsilon_row': 'FWIT limit',
            'note': 'FWIT limit is parameterized; its upper bound is supplied at solve time.'
        }


def build(experimental=False):
    m = Model()
    domains = DATA['decision_variables']['domains']
    q = {}
    for w in WELLS:
        if w in DATA['decision_variables']['fixed']:
            a = DATA['decision_variables']['fixed'][w]
            q[w] = m.var(f'q.{w}', a, a)
        else:
            a, b = domains[w]
            q[w] = m.var(f'q.{w}', a, b)
    m.le({j: 1 for j in q.values()}, DATA['decision_variables']['capacity_requested'], 'requested capacity')
    Q = m.var('Q')
    m.eq({Q: 20, **{j: -1 for j in q.values()}}, -600, 'Q definition')
    own3 = m.var('own.INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80, 'own INJECT3 definition')
    own2 = m.pwl('own2.INJECT3', own3, DATA['pwl_functions']['own2_INJECT3']['nodes'], DATA['pwl_functions']['own2_INJECT3']['values'])
    Q2 = m.pwl('Q2', Q, DATA['pwl_functions']['Q2']['nodes'], DATA['pwl_functions']['Q2']['values'])
    r = {}
    for w in WELLS:
        coeff = DATA['layer1_deficit_models'][w]
        if not coeff:
            r[w] = m.var(f'r.{w}')
            m.eq({r[w]: 1, q[w]: -1}, 0, f'{w}: zero deficit')
            continue
        L, U = DATA['deficit_bounds'][w]
        # Auxiliary certified interval bounds only; outward padding protects decimal rounding.
        L -= 1e-7; U += 1e-7
        d = m.var(f'd.{w}')
        terms = {d: 1, Q: -coeff.get('Q', 0), Q2: -coeff.get('Q2', 0),
                 own2: -coeff.get('own2', 0)}
        if 'own' in coeff:
            terms[q[w]] = -coeff['own']/20
        rhs = coeff.get('intercept', 0) - coeff.get('own', 0)*4
        m.eq(terms, rhs, f'{w}: deficit formula')
        # a = max(d,0), b=1 on the nonnegative branch.
        a = m.var(f'positive_deficit.{w}', 0, max(0, U))
        b = m.var(f'deficit_nonnegative.{w}', 0, 1, True)
        m.ge({a: 1, d: -1}, 0, f'{w}: positive >= deficit')
        m.le({a: 1, b: -max(0, U)}, 0, f'{w}: positive zero branch')
        m.le({a: 1, d: -1, b: -L}, -L, f'{w}: positive identity branch')
        # c = min(a,q); t=1 on the a branch. Exact even if upper clip activates.
        c = m.var(f'clip.{w}', 0, max(0, U))
        t = m.var(f'clip_below_requested.{w}', 0, 1, True)
        qmin, qmax = m.lo[q[w]], m.hi[q[w]]
        m.le({c: 1, a: -1}, 0, f'{w}: clip <= positive')
        m.le({c: 1, q[w]: -1}, 0, f'{w}: clip <= requested')
        M = max(0, U-qmin)
        m.ge({c: 1, a: -1, t: -M}, -M, f'{w}: clip positive branch')
        m.ge({c: 1, q[w]: -1, t: qmax}, 0, f'{w}: clip requested branch')
        r[w] = m.var(f'r.{w}')
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0, f'{w}: realized definition')
    Z = m.var('Z')
    m.eq({Z: 20, **{j: -1 for j in r.values()}}, -600, 'Z definition')
    Z2 = m.pwl('Z2', Z, DATA['pwl_functions']['Z2']['nodes'], DATA['pwl_functions']['Z2']['values'])
    f = DATA['layer2']['FOPT']['coefficients']
    FOPT = m.var('FOPT')
    terms = {FOPT: 1, Z2: -f['Z2']}
    for i, w in enumerate(WELLS, 1):
        terms[r[w]] = -f[f'r{i}']/20
    m.eq(terms, f['intercept']-sum(f[f'r{i}']*4 for i in range(1, 9)), 'FOPT definition')
    fw = DATA['layer2']['FWIT']['coefficients']
    FWIT = m.var('FWIT')
    m.eq({FWIT: 1, Z: -fw['Z']}, fw['intercept'], 'FWIT definition')
    m.le({FWIT: 1}, np.inf, 'FWIT limit')
    m.obj[FOPT] = 1
    regimes = {}
    if experimental:
        ext = DATA['experimental_extension']
        for w in ext['wells']:
            y = m.var(f'regime.{w}', 0, 1, True)
            regimes[w] = y
            low, high = domains[w]
            T = ext['regime_threshold']
            m.le({q[w]: 1, y: -(high-T)}, T, f'{w}: low regime')
            m.ge({q[w]: 1, y: -(T-low)}, low, f'{w}: high regime')
        m.le({q[w]: 1 for w in ext['wells']}, ext['group_capacity'], 'experimental group capacity')
        m.le({j: 1 for j in regimes.values()}, ext['max_high_regimes'], 'experimental high regime count')
    return m, q, r, FOPT, FWIT, regimes


def interp(x, spec):
    nodes, vals = spec['nodes'], spec['values']
    if x < nodes[0]-1e-6 or x > nodes[-1]+1e-6:
        raise ValueError(f'PWL argument {x} outside public nodes')
    x = min(max(x, nodes[0]), nodes[-1])
    for j in range(len(nodes)-1):
        if x <= nodes[j+1]+1e-10:
            t = (x-nodes[j])/(nodes[j+1]-nodes[j])
            return vals[j]+t*(vals[j+1]-vals[j])
    return vals[-1]


def evaluate(requested):
    q = requested
    Q = (sum(q.values())-600)/20
    p = DATA['pwl_functions']
    own3 = (q['INJECT3']-80)/20
    own2 = interp(own3, p['own2_INJECT3'])
    Q2 = interp(Q, p['Q2'])
    realized, deficits = {}, {}
    for w in WELLS:
        c = DATA['layer1_deficit_models'][w]
        own = (q[w]-80)/20
        d = c.get('intercept', 0)+c.get('Q', 0)*Q+c.get('own', 0)*own+c.get('own2', 0)*own2+c.get('Q2', 0)*Q2
        deficits[w] = d
        realized[w] = q[w]-min(max(d, 0), q[w])
    Z = (sum(realized.values())-600)/20
    Z2 = interp(Z, p['Z2'])
    fc = DATA['layer2']['FOPT']['coefficients']
    FOPT = fc['intercept']+sum(fc[f'r{i}']*(realized[w]-80)/20 for i, w in enumerate(WELLS, 1))+fc['Z2']*Z2
    fw = DATA['layer2']['FWIT']['coefficients']
    FWIT = fw['intercept']+fw['Z']*Z
    return {'realized': realized, 'R': sum(realized.values()), 'FOPT': FOPT,
            'FWIT': FWIT, 'deficits': deficits, 'Q': Q, 'Z': Z}


def solve(epsilon, experimental=False):
    m, q, r, FOPT, FWIT, regimes = build(experimental)
    i = m.tags.index('FWIT limit')
    m.row_hi[i] = epsilon
    c = np.zeros(len(m.names)); c[FOPT] = -1/1000
    result = milp(c, integrality=np.array(m.integer), bounds=Bounds(m.lo, m.hi),
                  constraints=LinearConstraint(m.matrix(), m.row_lo, m.row_hi),
                  options={'mip_rel_gap': 1e-9, 'time_limit': 300})
    status = {0: 'optimal', 1: 'limit', 2: 'infeasible', 3: 'unbounded', 4: 'error'}.get(result.status, 'error')
    out = {'status': status, 'epsilon_FWIT': epsilon, 'requested': None, 'realized': None,
           'R': None, 'FOPT': None, 'FWIT': None, 'solver_gap': None}
    if result.x is not None:
        requested = {w: float(result.x[j]) for w, j in q.items()}
        ev = evaluate(requested)
        out.update({key: ev[key] for key in ('realized', 'R', 'FOPT', 'FWIT')})
        out['requested'] = requested
        out['solver_gap'] = float(result.mip_gap) if result.mip_gap is not None else None
        if experimental:
            out['regimes'] = {w: int(round(result.x[j])) for w, j in regimes.items()}
        # Preserve solver outcome as evidence if an unexpected numerical discrepancy appears.
        out['validation'] = {'max_realized_residual': max(abs(ev['realized'][w]-result.x[r[w]]) for w in WELLS),
                             'FOPT_residual': abs(ev['FOPT']-result.x[FOPT]),
                             'FWIT_residual': abs(ev['FWIT']-result.x[FWIT]),
                             'capacity_residual': max(0, sum(requested.values())-636),
                             'epsilon_residual': max(0, ev['FWIT']-epsilon)}
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', required=True, type=float)
    parser.add_argument('--output', required=True)
    parser.add_argument('--experimental', action='store_true', help='Apply public experimental regime restrictions')
    parser.add_argument('--export-model', help='Write the coefficient-level MILP JSON')
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('--epsilon must be finite')
    if args.export_model:
        m, *_ = build(args.experimental)
        Path(args.export_model).write_text(json.dumps(m.export(args.experimental), indent=2, allow_nan=False)+'\n')
    try:
        result = solve(args.epsilon, args.experimental)
    except Exception as exc:
        result = {'status': 'error', 'epsilon_FWIT': args.epsilon, 'requested': None,
                  'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
                  'solver_gap': None, 'error': f'{type(exc).__name__}: {exc}'}
    Path(args.output).write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps({'status': result['status'], 'output': args.output}))


if __name__ == '__main__':
    main()
