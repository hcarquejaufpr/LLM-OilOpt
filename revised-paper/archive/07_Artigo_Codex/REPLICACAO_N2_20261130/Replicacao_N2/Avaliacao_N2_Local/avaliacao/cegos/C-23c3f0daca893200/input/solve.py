#!/usr/bin/env python3
"""Exact mixed-integer linear representation of the public P2 problem."""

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
        self.names, self.lb, self.ub, self.integer = [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lo)
        self.ub.append(1.0 if binary else hi)
        self.integer.append(int(binary))
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append(terms)
        self.row_lb.append(lo)
        self.row_ub.append(hi)

    def eq(self, terms, rhs=0.0):
        self.row(terms, rhs, rhs)

    def le(self, terms, rhs):
        self.row(terms, hi=rhs)

    def indicator_le(self, terms, rhs, selector, valid_max):
        # selector=1 activates the inequality. Bounds are used only for M.
        M = max(0.0, valid_max - rhs) + 1e-7
        self.le({**terms, selector: M}, rhs + M)

    def indicator_eq(self, terms, rhs, selector, valid_min, valid_max):
        self.indicator_le(terms, rhs, selector, valid_max)
        self.indicator_le({i: -v for i, v in terms.items()}, -rhs,
                          selector, -valid_min)

    def matrix(self):
        rr, cc, vv = [], [], []
        for k, terms in enumerate(self.rows):
            for j, v in terms.items():
                if v:
                    rr.append(k); cc.append(j); vv.append(v)
        return coo_matrix((vv, (rr, cc)), shape=(len(self.rows),
                           len(self.names))).tocsr()


def pwl(m, name, argument, spec):
    """One selected segment, with a fraction within that segment."""
    xs, ys = spec['nodes'], spec['values']
    if len(xs) != len(ys) or len(xs) < 2 or any(
            b <= a for a, b in zip(xs, xs[1:])):
        raise ValueError(f'invalid PWL nodes: {name}')
    value = m.var(name)
    seg = [m.var(f'{name}_segment_{j}', binary=True)
           for j in range(len(xs)-1)]
    frac = [m.var(f'{name}_fraction_{j}', 0, 1)
            for j in range(len(xs)-1)]
    m.eq({s: 1 for s in seg}, 1)
    for s, t in zip(seg, frac):
        m.le({t: 1, s: -1}, 0)
    ax = {argument: 1}
    ay = {value: 1}
    for j, (s, t) in enumerate(zip(seg, frac)):
        ax[s] = -xs[j]; ax[t] = -(xs[j+1]-xs[j])
        ay[s] = -ys[j]; ay[t] = -(ys[j+1]-ys[j])
    m.eq(ax)
    m.eq(ay)
    return value


def build(problem, epsilon):
    m = MILP()
    wells = problem['wells']
    dv = problem['decision_variables']
    qbounds = {**{w: (v, v) for w, v in dv['fixed'].items()},
               **{w: tuple(v) for w, v in dv['domains'].items()}}
    q = {w: m.var('q_' + w, *qbounds[w]) for w in wells}
    r = {w: m.var('r_' + w) for w in wells}
    d = {w: m.var('deficit_' + w) for w in wells}
    m.le({v: 1 for v in q.values()}, dv['capacity_requested'])

    Q = m.var('Q')
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var('own_INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    p = problem['pwl_functions']
    own2 = pwl(m, 'own2_INJECT3', own3, p['own2_INJECT3'])
    Q2 = pwl(m, 'Q2', Q, p['Q2'])

    for w in wells:
        c = problem['layer1_deficit_models'][w]
        # d = intercept + own*(q-80)/20 + Q*Q + PWL terms.
        terms = {d[w]: 1, Q: -c.get('Q', 0),
                 q[w]: -c.get('own', 0)/20}
        rhs = c.get('intercept', 0) - 4*c.get('own', 0)
        if w == 'INJECT3':
            terms[own2] = -c['own2']
            terms[Q2] = -c['Q2']
        m.eq(terms, rhs)

        lo_q, hi_q = qbounds[w]
        lo_d, hi_d = problem['deficit_bounds'][w]
        lo_r, hi_r = problem['realized_bounds'][w]
        cases = [m.var(f'clip_{w}_{k}', binary=True) for k in range(3)]
        m.eq({v: 1 for v in cases}, 1)
        # Case 0: d<=0, r=q.
        m.indicator_le({d[w]: 1}, 0, cases[0], hi_d)
        m.indicator_eq({r[w]: 1, q[w]: -1}, 0, cases[0],
                       lo_r-hi_q, hi_r-lo_q)
        # Case 1: 0<=d<=q, r=q-d.
        m.indicator_le({d[w]: -1}, 0, cases[1], -lo_d)
        m.indicator_le({d[w]: 1, q[w]: -1}, 0, cases[1], hi_d-lo_q)
        m.indicator_eq({r[w]: 1, q[w]: -1, d[w]: 1}, 0, cases[1],
                       lo_r-hi_q+lo_d, hi_r-lo_q+hi_d)
        # Case 2: d>=q, r=0.
        m.indicator_le({q[w]: 1, d[w]: -1}, 0, cases[2], hi_q-lo_d)
        m.indicator_eq({r[w]: 1}, 0, cases[2], lo_r, hi_r)

    R = m.var('R')
    m.eq({R: 1, **{v: -1 for v in r.values()}})
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = pwl(m, 'Z2', Z, p['Z2'])
    fc = problem['layer2']['FOPT']['coefficients']
    FOPT = m.var('FOPT')
    fterms = {FOPT: 1, Z2: -fc['Z2']}
    for i, w in enumerate(wells, 1):
        fterms[r[w]] = -fc[f'r{i}']/20
    m.eq(fterms, fc['intercept']-4*sum(fc[f'r{i}'] for i in range(1, 9)))
    fw = problem['layer2']['FWIT']['coefficients']
    FWIT = m.var('FWIT')
    m.eq({FWIT: 1, Z: -fw['Z']}, fw['intercept'])
    m.le({FWIT: 1}, epsilon)

    regimes = {}
    if 'experimental_extension' in problem:
        ext = problem['experimental_extension']
        h = ext['regime_threshold']
        for w in ext['wells']:
            y = m.var('regime_' + w, binary=True)
            regimes[w] = y
            lo, hi = qbounds[w]
            m.le({q[w]: 1, y: -(hi-h)}, h)
            m.le({q[w]: -1, y: h-lo}, -lo)
        m.le({v: 1 for v in regimes.values()}, ext['max_high_regimes'])
        m.le({q[w]: 1 for w in ext['wells']}, ext['group_capacity'])

    objective = np.zeros(len(m.names))
    objective[FOPT] = -1
    return m, objective, {'q': q, 'r': r, 'R': R, 'FOPT': FOPT,
                          'FWIT': FWIT, 'regimes': regimes}


def solve(epsilon):
    problem = json.loads((ROOT/'shared/problema_p2_public.json').read_text())
    m, c, ix = build(problem, epsilon)
    result = milp(c, integrality=np.array(m.integer),
                  bounds=Bounds(m.lb, m.ub),
                  constraints=LinearConstraint(m.matrix(), m.row_lb, m.row_ub),
                  options={'mip_rel_gap': 1e-9})
    if result.x is None:
        return {'status': 'infeasible' if result.status == 2 else 'error',
                'epsilon_FWIT': epsilon, 'message': result.message}
    x = result.x
    out = {'status': 'optimal' if result.status == 0 else 'feasible',
           'epsilon_FWIT': epsilon,
           'requested': {w: float(x[j]) for w, j in ix['q'].items()},
           'realized': {w: float(x[j]) for w, j in ix['r'].items()},
           'R': float(x[ix['R']]), 'FOPT': float(x[ix['FOPT']]),
           'FWIT': float(x[ix['FWIT']]),
           'solver_gap': float(result.mip_gap) if result.mip_gap is not None else None}
    if ix['regimes']:
        out['regimes'] = {w: int(round(x[j])) for w, j in ix['regimes'].items()}
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    answer = solve(args.epsilon)
    args.output.write_text(json.dumps(answer, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
