#!/usr/bin/env python3
"""Exact MILP for the public P2 piecewise-linear surrogate."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer = [], [], [], []
        self.rows, self.low, self.high = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lo)
        self.ub.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append(terms)
        self.low.append(lo)
        self.high.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, label, argument, spec):
        xs, ys = spec['nodes'], spec['values']
        if len(xs) != len(ys) or len(xs) < 2 or any(b <= a for a, b in zip(xs, xs[1:])):
            raise ValueError(f'Invalid PWL nodes: {label}')
        value = self.var(f'pwl_{label}')
        chosen, fraction = [], []
        for j in range(len(xs) - 1):
            chosen.append(self.var(f'{label}_segment_{j}', binary=True))
            fraction.append(self.var(f'{label}_fraction_{j}', 0, 1))
            self.row({fraction[-1]: 1, chosen[-1]: -1}, hi=0)
        self.eq({i: 1 for i in chosen}, 1)
        xrow, yrow = {argument: 1}, {value: 1}
        for j, (b, t) in enumerate(zip(chosen, fraction)):
            xrow[b] = -xs[j]
            xrow[t] = -(xs[j + 1] - xs[j])
            yrow[b] = -ys[j]
            yrow[t] = -(ys[j + 1] - ys[j])
        self.eq(xrow, 0)
        self.eq(yrow, 0)
        return value

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for k, row in enumerate(self.rows):
            for i, a in row.items():
                if a:
                    rr.append(k)
                    cc.append(i)
                    vv.append(a)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(a, self.low, self.high),
                    options={'mip_rel_gap': 1e-9})


def build(p, epsilon):
    m = Model()
    wells = p['wells']
    dv = p['decision_variables']
    q, r = {}, {}
    for w in wells:
        lo, hi = ([dv['fixed'][w]] * 2 if w in dv['fixed'] else dv['domains'][w])
        q[w] = m.var('q_' + w, lo, hi)
        r[w] = m.var('r_' + w, 0, hi)
    m.row({q[w]: 1 for w in wells}, hi=dv['capacity_requested'])
    Q, Z, R = m.var('Q'), m.var('Z'), m.var('R')
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    m.eq({R: 1, **{r[w]: -1 for w in wells}}, 0)
    m.eq({Z: 20, **{r[w]: -1 for w in wells}}, -600)

    own3 = m.var('own_INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    f = p['pwl_functions']
    own2 = m.pwl('own2_INJECT3', own3, f['own2_INJECT3'])
    Q2 = m.pwl('Q2', Q, f['Q2'])
    Z2 = m.pwl('Z2', Z, f['Z2'])

    for w in wells:
        coeff = p['layer1_deficit_models'][w]
        d = m.var('deficit_' + w)
        row = {d: 1}
        if coeff.get('own'):
            row[q[w]] = -coeff['own'] / 20
        if coeff.get('Q'):
            row[Q] = -coeff['Q']
        if coeff.get('own2'):
            row[own2] = -coeff['own2']
        if coeff.get('Q2'):
            row[Q2] = -coeff['Q2']
        m.eq(row, coeff.get('intercept', 0) - 4 * coeff.get('own', 0))
        L, U = p['deficit_bounds'][w]
        qmin = dv['fixed'][w] if w in dv['fixed'] else dv['domains'][w][0]
        if U >= qmin:
            raise ValueError(f'Public bound does not certify upper clipping is inactive: {w}')
        if L == U == 0:
            m.eq({r[w]: 1, q[w]: -1}, 0)
        elif L >= 0:
            m.eq({r[w]: 1, q[w]: -1, d: 1}, 0)
        elif U <= 0:
            m.eq({r[w]: 1, q[w]: -1}, 0)
        else:
            t = m.var('clipped_deficit_' + w, 0)
            active = m.var('positive_deficit_' + w, binary=True)
            m.row({t: 1, d: -1}, lo=0)
            m.row({t: 1, d: -1, active: -L}, hi=-L)
            m.row({t: 1, active: -U}, hi=0)
            m.eq({r[w]: 1, q[w]: -1, t: 1}, 0)

    fc = p['layer2']['FOPT']['coefficients']
    FOPT = m.var('FOPT')
    frow = {FOPT: 1, Z2: -fc['Z2']}
    for i, w in enumerate(wells, 1):
        frow[r[w]] = -fc[f'r{i}'] / 20
    m.eq(frow, fc['intercept'] - 4 * sum(fc[f'r{i}'] for i in range(1, len(wells) + 1)))
    fw = p['layer2']['FWIT']['coefficients']
    FWIT = m.var('FWIT')
    m.eq({FWIT: 1, Z: -fw['Z']}, fw['intercept'])
    m.row({FWIT: 1}, hi=epsilon)

    regimes = {}
    if 'experimental_extension' in p:
        ext = p['experimental_extension']
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            y = m.var('regime_' + w, binary=True)
            regimes[w] = y
            lo, hi = dv['domains'][w]
            # q <= T + (hi-T)y; q >= lo + (T-lo)y.
            m.row({q[w]: 1, y: -(hi - threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold - lo)}, lo=lo)
        m.row({regimes[w]: 1 for w in regimes}, hi=ext['max_high_regimes'])
        m.row({q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])
    return m, q, r, R, FOPT, FWIT, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', required=True, type=float)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    p = json.loads((ROOT / 'shared/problema_p2_public.json').read_text())
    m, q, r, R, FOPT, FWIT, regimes = build(p, args.epsilon)
    result = m.solve(FOPT)
    if result.x is None:
        payload = {'status': 'infeasible' if result.status == 2 else 'error',
                   'epsilon_FWIT': args.epsilon, 'requested': None, 'realized': None,
                   'R': None, 'FOPT': None, 'FWIT': None, 'solver_gap': None}
    else:
        x = result.x
        payload = {'status': 'optimal' if result.status == 0 else 'limit',
                   'epsilon_FWIT': args.epsilon,
                   'requested': {w: float(x[i]) for w, i in q.items()},
                   'realized': {w: float(x[i]) for w, i in r.items()},
                   'R': float(x[R]), 'FOPT': float(x[FOPT]), 'FWIT': float(x[FWIT]),
                   'solver_gap': float(result.mip_gap)}
        if regimes:
            payload['regimes'] = {w: int(round(x[i])) for w, i in regimes.items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2) + '\n')
    if result.x is None:
        raise SystemExit(f'MILP {payload["status"]}: {result.message}')


if __name__ == '__main__':
    main()
