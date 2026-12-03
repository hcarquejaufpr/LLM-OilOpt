#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 v3 problem."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / 'shared/problema_p2_public.json').read_text())


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.lower, self.upper = [], [], []

    def var(self, name, lb=-math.inf, ub=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lb)
        self.ub.append(1 if binary else ub)
        self.integrality.append(int(binary))
        return i

    def row(self, terms, lower=-math.inf, upper=math.inf):
        self.rows.append({i: v for i, v in terms.items() if v != 0})
        self.lower.append(lower)
        self.upper.append(upper)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def le(self, terms, rhs):
        self.row(terms, upper=rhs)

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for k, row in enumerate(self.rows):
            for i, value in row.items():
                rr.append(k); cc.append(i); vv.append(value)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for i, v in objective.items():
            c[i] = -v
        return milp(c, integrality=np.array(self.integrality),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(a, self.lower, self.upper),
                    options={'mip_rel_gap': 1e-9})


def pwl(m, name, x, spec):
    nodes, values = spec['nodes'], spec['values']
    y = m.var(name)
    b = [m.var(f'{name}_segment_{j}', binary=True) for j in range(len(nodes)-1)]
    t = [m.var(f'{name}_fraction_{j}', 0, 1) for j in range(len(b))]
    m.eq({i: 1 for i in b}, 1)
    for bj, tj in zip(b, t):
        m.le({tj: 1, bj: -1}, 0)
    xrow, yrow = {x: 1}, {y: 1}
    for j, (bj, tj) in enumerate(zip(b, t)):
        xrow[bj] = -nodes[j]
        xrow[tj] = -(nodes[j+1]-nodes[j])
        yrow[bj] = -values[j]
        yrow[tj] = -(values[j+1]-values[j])
    m.eq(xrow, 0)
    m.eq(yrow, 0)
    return y


def build(epsilon):
    p, m = DATA, Model()
    wells = p['wells']
    q, r, d, clip = {}, {}, {}, {}
    for w in wells:
        if w in p['decision_variables']['fixed']:
            value = p['decision_variables']['fixed'][w]
            q[w] = m.var('q_'+w, value, value)
        else:
            lo, hi = p['decision_variables']['domains'][w]
            q[w] = m.var('q_'+w, lo, hi)
    m.le({v: 1 for v in q.values()}, p['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var('own_INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    own2_3 = pwl(m, 'own2_INJECT3', own3, p['pwl_functions']['own2_INJECT3'])
    Q2 = pwl(m, 'Q2', Q, p['pwl_functions']['Q2'])
    for w in wells:
        coef = p['layer1_deficit_models'][w]
        if not coef:
            r[w] = m.var('r_'+w)
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d[w] = m.var('deficit_'+w)
        row = {d[w]: 1, Q: -coef.get('Q', 0), Q2: -coef.get('Q2', 0)}
        rhs = coef.get('intercept', 0)
        if 'own' in coef:
            if w == 'INJECT3':
                row[own3] = -coef['own']
            else:
                row[q[w]] = -coef['own']/20
                rhs -= 4*coef['own']
        if 'own2' in coef:
            row[own2_3] = -coef['own2']
        m.eq(row, rhs)
        L, U = p['deficit_bounds'][w]
        if not (L <= 0 <= U):
            raise ValueError('Auxiliary deficit bounds do not straddle zero')
        clip[w] = m.var('clip_'+w)
        positive = m.var('positive_'+w, binary=True)
        # clip = max(deficit,0), exact by valid Big-M bounds.
        m.row({clip[w]: 1, d[w]: -1}, lower=0)
        m.row({clip[w]: 1}, lower=0)
        m.le({clip[w]: 1, d[w]: -1, positive: -L}, -L)
        m.le({clip[w]: 1, positive: -U}, 0)
        r[w] = m.var('r_'+w)
        m.eq({r[w]: 1, q[w]: -1, clip[w]: 1}, 0)
        # U < min q, so clip(deficit,0,q) = max(deficit,0).
        qmin = p['decision_variables']['fixed'].get(w, p['decision_variables']['domains'].get(w, [None])[0])
        if U >= qmin:
            raise ValueError('Cannot justify upper clipping simplification')
    R = m.var('R')
    m.eq({R: 1, **{v: -1 for v in r.values()}}, 0)
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = pwl(m, 'Z2', Z, p['pwl_functions']['Z2'])
    fcoef = p['layer2']['FOPT']['coefficients']
    FOPT = m.var('FOPT')
    frow = {FOPT: 1, Z2: -fcoef['Z2']}
    for j, w in enumerate(wells, 1):
        beta = fcoef['r'+str(j)]
        frow[r[w]] = -beta/20
    m.eq(frow, fcoef['intercept'] - 4*sum(fcoef['r'+str(j)] for j in range(1, 9)))
    wcoef = p['layer2']['FWIT']['coefficients']
    FWIT = m.var('FWIT')
    m.eq({FWIT: 1, Z: -wcoef['Z']}, wcoef['intercept'])
    m.le({FWIT: 1}, epsilon)
    ext = p.get('experimental_extension')
    regimes = {}
    if ext:
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            y = m.var('regime_'+w, binary=True)
            regimes[w] = y
            lo, hi = p['decision_variables']['domains'][w]
            # y=0: q<=T; y=1: q>=T. Equality belongs to both.
            m.le({q[w]: 1, y: -(hi-threshold)}, threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lower=lo)
        m.le({q[w]: 1 for w in ext['wells']}, ext['group_capacity'])
        m.le({v: 1 for v in regimes.values()}, ext['max_high_regimes'])
    return m, q, r, R, FOPT, FWIT, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', required=True, type=float)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('--epsilon must be finite')
    result = {'status': 'error', 'epsilon_FWIT': args.epsilon, 'requested': None,
              'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
              'solver_gap': None}
    if DATA.get('experimental_extension'):
        result['regimes'] = None
    try:
        m, q, r, R, FOPT, FWIT, regimes = build(args.epsilon)
        sol = m.solve({FOPT: 1})
        result['status'] = {0: 'optimal', 1: 'limit', 2: 'infeasible',
                            3: 'unbounded', 4: 'solver_error'}.get(sol.status, 'solver_error')
        if sol.x is not None:
            x = sol.x
            result.update(requested={w: float(x[i]) for w, i in q.items()},
                          realized={w: float(x[i]) for w, i in r.items()},
                          R=float(x[R]), FOPT=float(x[FOPT]), FWIT=float(x[FWIT]),
                          solver_gap=float(sol.mip_gap) if sol.mip_gap is not None else None)
            if regimes:
                result['regimes'] = {w: int(round(x[i])) for w, i in regimes.items()}
        if sol.status != 0:
            result['message'] = str(sol.message)
    except Exception as exc:
        result['message'] = f'{type(exc).__name__}: {exc}'
    Path(args.output).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    if result['status'] not in ('optimal', 'infeasible'):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
