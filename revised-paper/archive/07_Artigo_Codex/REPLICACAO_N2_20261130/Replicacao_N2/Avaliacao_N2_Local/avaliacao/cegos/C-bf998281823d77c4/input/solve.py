#!/usr/bin/env python3
"""Exact MILP for the public P2 piecewise-linear mathematical problem."""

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

    def var(self, name, lower=-np.inf, upper=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lower)
        self.upper.append(1 if binary else upper)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, terms, lower=-np.inf, upper=np.inf):
        self.rows.append({i: v for i, v in terms.items() if v != 0})
        self.row_lower.append(lower)
        self.row_upper.append(upper)

    def eq(self, terms, rhs=0):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, table):
        """An exact union of closed line segments, with no extrapolation."""
        xs, ys = table['nodes'], table['values']
        assert len(xs) == len(ys) and all(a < b for a, b in zip(xs, xs[1:]))
        y = self.var(name)
        b = [self.var(f'{name}.segment[{j}]', binary=True) for j in range(len(xs)-1)]
        t = [self.var(f'{name}.fraction[{j}]', lower=0, upper=1) for j in range(len(b))]
        self.eq({i: 1 for i in b}, 1)
        for bj, tj in zip(b, t):
            self.row({tj: 1, bj: -1}, upper=0)
        xrow, yrow = {x: 1}, {y: 1}
        for j, (bj, tj) in enumerate(zip(b, t)):
            xrow[bj] = -xs[j]
            xrow[tj] = -(xs[j+1]-xs[j])
            yrow[bj] = -ys[j]
            yrow[tj] = -(ys[j+1]-ys[j])
        self.eq(xrow)
        self.eq(yrow)
        return y

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for j, row in enumerate(self.rows):
            for i, a in row.items():
                rr.append(j); cc.append(i); vv.append(a)
        a = coo_array((np.array(vv), (np.array(rr, dtype=np.int32),
                                      np.array(cc, dtype=np.int32))),
                      shape=(len(self.rows), len(self.names))).tocsc()
        c = np.zeros(len(self.names))
        c[objective] = -1
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(a, self.row_lower, self.row_upper),
                    options={'mip_rel_gap': 1e-9})


def build(p, epsilon):
    m = Model()
    wells = p['wells']
    domain = {**{w: [v, v] for w, v in p['decision_variables']['fixed'].items()},
              **p['decision_variables']['domains']}
    q = {w: m.var('q.'+w, *domain[w]) for w in wells}
    Q = m.var('Q')
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    m.row({q[w]: 1 for w in wells}, upper=p['decision_variables']['capacity_requested'])

    own3 = m.var('own.INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    own2 = m.pwl('own2.INJECT3', own3, p['pwl_functions']['own2_INJECT3'])
    Q2 = m.pwl('Q2', Q, p['pwl_functions']['Q2'])

    r = {}
    for w in wells:
        d = m.var('deficit.'+w)
        h = m.var('clipped_deficit.'+w, lower=0)
        r[w] = m.var('r.'+w)
        coeff = p['layer1_deficit_models'][w]
        # d = intercept + own*(q-80)/20 + Q*Q + own2*PWL + Q2*PWL.
        row = {d: 1}
        if 'own' in coeff:
            row[q[w]] = -coeff['own']/20
        if 'Q' in coeff:
            row[Q] = -coeff['Q']
        if 'own2' in coeff:
            row[own2] = -coeff['own2']
        if 'Q2' in coeff:
            row[Q2] = -coeff['Q2']
        m.eq(row, coeff.get('intercept', 0)-80*coeff.get('own', 0)/20)

        L, U = p['deficit_bounds'][w]
        # Public interval bounds are used only as Big-M constants. The
        # additional upper clipping branch is unreachable over this domain.
        assert U < domain[w][0] or L == U == 0
        if L == U == 0:
            m.eq({h: 1})
        else:
            z = m.var('positive_deficit.'+w, binary=True)
            # Conservative outward rounding protects published decimal bounds.
            L -= 1e-5
            U += 1e-5
            m.row({h: 1, d: -1}, lower=0)
            m.row({h: 1, z: -U}, upper=0)
            m.row({h: 1, d: -1, z: -L}, upper=-L)
        m.eq({r[w]: 1, q[w]: -1, h: 1})

    R = m.var('R')
    m.eq({R: 1, **{r[w]: -1 for w in wells}})
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl('Z2', Z, p['pwl_functions']['Z2'])

    fw = p['layer2']['FWIT']['coefficients']
    FWIT = m.var('FWIT')
    m.eq({FWIT: 1, Z: -fw['Z']}, fw['intercept'])
    m.row({FWIT: 1}, upper=epsilon)

    fc = p['layer2']['FOPT']['coefficients']
    FOPT = m.var('FOPT')
    frow = {FOPT: 1, Z2: -fc['Z2']}
    for i, w in enumerate(wells, 1):
        frow[r[w]] = -fc[f'r{i}']/20
    m.eq(frow, fc['intercept']-sum(4*fc[f'r{i}'] for i in range(1, len(wells)+1)))

    regimes = {}
    if 'experimental_extension' in p:
        e = p['experimental_extension']
        threshold = e['regime_threshold']
        for w in e['wells']:
            lo, hi = domain[w]
            assert lo <= threshold <= hi
            y = m.var('regime.'+w, binary=True)
            regimes[w] = y
            # y=0: q<=threshold. y=1: q>=threshold. Both include equality.
            m.row({q[w]: 1, y: -(hi-threshold)}, upper=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lower=lo)
        m.row({regimes[w]: 1 for w in e['wells']}, upper=e['max_high_regimes'])
        m.row({q[w]: 1 for w in e['wells']}, upper=e['group_capacity'])
    return m, q, r, R, FOPT, FWIT, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', required=True, type=float)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    p = json.loads((ROOT/'shared/problema_p2_public.json').read_text())
    m, q, r, R, FOPT, FWIT, regimes = build(p, args.epsilon)
    result = m.solve(FOPT)
    if result.x is None:
        payload = {'status': 'infeasible' if result.status == 2 else 'error',
                   'epsilon_FWIT': args.epsilon, 'message': result.message}
    else:
        x = result.x
        payload = {'status': 'optimal' if result.status == 0 else 'limit_reached',
                   'epsilon_FWIT': args.epsilon,
                   'requested': {w: float(x[i]) for w, i in q.items()},
                   'realized': {w: float(x[i]) for w, i in r.items()},
                   'R': float(x[R]), 'FOPT': float(x[FOPT]),
                   'FWIT': float(x[FWIT]),
                   'solver_gap': float(result.mip_gap)}
        if regimes:
            payload['regimes'] = {w: int(round(x[i])) for w, i in regimes.items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2, allow_nan=False)+'\n')
    if result.x is None or result.status != 0:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
