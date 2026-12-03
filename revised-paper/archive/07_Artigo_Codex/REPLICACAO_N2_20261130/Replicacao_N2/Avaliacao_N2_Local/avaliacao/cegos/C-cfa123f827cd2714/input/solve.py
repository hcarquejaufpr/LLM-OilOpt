#!/usr/bin/env python3
"""Exact mixed-integer linear representation of the public P2 model."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent


class MILP:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({i: v for i, v in terms.items() if v})
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, label, x, table):
        """Disaggregated segment graph; one active interval and local coordinate."""
        xs, ys = table['nodes'], table['values']
        if len(xs) != len(ys) or len(xs) < 2 or any(b <= a for a, b in zip(xs, xs[1:])):
            raise ValueError(f'invalid PWL nodes: {label}')
        y = self.var(label)
        bins = [self.var(f'{label}.segment[{j}]', binary=True) for j in range(len(xs)-1)]
        local = [self.var(f'{label}.local[{j}]', lo=0, hi=1) for j in range(len(xs)-1)]
        self.eq({b: 1 for b in bins}, 1)
        for t, b in zip(local, bins):
            self.row({t: 1, b: -1}, hi=0)
        xrow, yrow = {x: 1}, {y: 1}
        for j, (b, t) in enumerate(zip(bins, local)):
            xrow[b] = -xs[j]
            xrow[t] = -(xs[j+1]-xs[j])
            yrow[b] = -ys[j]
            yrow[t] = -(ys[j+1]-ys[j])
        self.eq(xrow, 0)
        self.eq(yrow, 0)
        return y

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for j, row in enumerate(self.rows):
            for i, v in row.items():
                rr.append(j); cc.append(i); vv.append(v)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for i, v in objective.items():
            c[i] = -v  # scipy minimizes
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix, self.row_lower, self.row_upper),
                    options={'mip_rel_gap': 1e-9})


def build(problem, epsilon):
    m = MILP()
    wells = problem['wells']
    dvars = problem['decision_variables']
    q = {}
    for w in wells:
        if w in dvars['fixed']:
            v = dvars['fixed'][w]
            q[w] = m.var('q.'+w, v, v)
        else:
            lo, hi = dvars['domains'][w]
            q[w] = m.var('q.'+w, lo, hi)
    m.row({v: 1 for v in q.values()}, hi=dvars['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    Q2 = m.pwl('Q2', Q, problem['pwl_functions']['Q2'])
    own3 = m.var('own.INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    own3sq = m.pwl('own2.INJECT3', own3, problem['pwl_functions']['own2_INJECT3'])

    r = {}
    for w in wells:
        terms = problem['layer1_deficit_models'][w]
        d = m.var('deficit.'+w)
        equation = {d: 1}
        intercept = terms.get('intercept', 0)
        if 'own' in terms:
            equation[q[w]] = equation.get(q[w], 0) - terms['own']/20
            intercept -= terms['own']*80/20
        if 'Q' in terms:
            equation[Q] = equation.get(Q, 0) - terms['Q']
        if 'own2' in terms:
            equation[own3sq] = -terms['own2']
        if 'Q2' in terms:
            equation[Q2] = -terms['Q2']
        m.eq(equation, intercept)
        c = m.var('clipped_deficit.'+w, lo=0)
        L, U = problem['deficit_bounds'][w]
        # U < minimum q for every well with a deficit, so min(max(d,0),q)=max(d,0).
        min_q = dvars['fixed'].get(w, dvars['domains'].get(w, [None])[0])
        if U >= min_q:
            raise ValueError(f'deficit bound does not certify clipping simplification: {w}')
        if L == U == 0:
            m.eq({c: 1}, 0)
        else:
            if not L < 0 < U:
                raise ValueError(f'unsupported deficit bounds: {w}')
            b = m.var('positive_deficit.'+w, binary=True)
            m.row({c: 1, d: -1}, lo=0)
            m.row({c: 1, d: -1, b: -L}, hi=-L)
            m.row({c: 1, b: -U}, hi=0)
        r[w] = m.var('r.'+w)
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)

    R = m.var('R')
    m.eq({R: 1, **{v: -1 for v in r.values()}}, 0)
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl('Z2', Z, problem['pwl_functions']['Z2'])

    fcoef = problem['layer2']['FOPT']['coefficients']
    fopt = m.var('FOPT')
    frow = {fopt: 1, Z2: -fcoef['Z2']}
    constant = fcoef['intercept']
    for i, w in enumerate(wells, 1):
        beta = fcoef[f'r{i}']
        frow[r[w]] = -beta/20
        constant -= beta*80/20
    m.eq(frow, constant)
    fwcoef = problem['layer2']['FWIT']['coefficients']
    fwit = m.var('FWIT')
    m.eq({fwit: 1, Z: -fwcoef['Z']}, fwcoef['intercept'])
    m.row({fwit: 1}, hi=epsilon)

    regimes = {}
    if 'experimental_extension' in problem:
        e = problem['experimental_extension']
        threshold = e['regime_threshold']
        for w in e['wells']:
            lo, hi = dvars['domains'][w]
            y = regimes[w] = m.var('regime.'+w, binary=True)
            # q <= T+(hi-T)y, q >= lo+(T-lo)y.
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({v: 1 for v in regimes.values()}, hi=e['max_high_regimes'])
        m.row({q[w]: 1 for w in e['wells']}, hi=e['group_capacity'])
    return m, {'q': q, 'r': r, 'R': R, 'FOPT': fopt, 'FWIT': fwit, 'regimes': regimes}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    problem = json.loads((ROOT/'shared/problema_p2_public.json').read_text())
    model, v = build(problem, args.epsilon)
    result = model.solve({v['FOPT']: 1})
    if result.x is None:
        output = {'status': 'infeasible' if result.status == 2 else 'error',
                  'epsilon_FWIT': args.epsilon, 'requested': None, 'realized': None,
                  'R': None, 'FOPT': None, 'FWIT': None, 'solver_gap': None}
        if v['regimes']:
            output['regimes'] = None
    else:
        x = result.x
        output = {'status': 'optimal' if result.status == 0 else 'limit',
                  'epsilon_FWIT': args.epsilon,
                  'requested': {w: float(x[i]) for w, i in v['q'].items()},
                  'realized': {w: float(x[i]) for w, i in v['r'].items()},
                  'R': float(x[v['R']]), 'FOPT': float(x[v['FOPT']]),
                  'FWIT': float(x[v['FWIT']]),
                  'solver_gap': float(result.mip_gap)}
        if v['regimes']:
            output['regimes'] = {w: int(round(x[i])) for w, i in v['regimes'].items()}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
