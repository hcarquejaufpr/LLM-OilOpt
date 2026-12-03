#!/usr/bin/env python3
"""Exact public P2 MILP; SciPy/HiGHS backend. No external data beyond the public JSON."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
PUBLIC = HERE / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.names, self.lo, self.hi, self.integer, self.cost = [], [], [], [], []
        self.rows, self.clo, self.chi = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, integer=False, cost=0):
        j = len(self.names)
        self.names.append(name)
        self.lo.append(lo)
        self.hi.append(hi)
        self.integer.append(int(integer))
        self.cost.append(cost)
        return j

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({j: a for j, a in terms.items() if a != 0})
        self.clo.append(lo)
        self.chi.append(hi)

    def eq(self, terms, value=0):
        self.row(terms, value, value)

    def solve(self, time_limit=None):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                ii.append(i); jj.append(j); vv.append(v)
        A = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        opts = {'mip_rel_gap': 1e-10}
        if time_limit is not None:
            opts['time_limit'] = time_limit
        return milp(np.asarray(self.cost), integrality=np.asarray(self.integer),
                    bounds=Bounds(self.lo, self.hi),
                    constraints=LinearConstraint(A, self.clo, self.chi), options=opts)


def add_pwl(m, label, x, table):
    """One selected closed segment and one local interpolation fraction."""
    nodes, values = table['nodes'], table['values']
    y = m.var(label)
    b = [m.var(f'{label}.segment.{j}', 0, 1, True) for j in range(len(nodes)-1)]
    t = [m.var(f'{label}.fraction.{j}', 0, 1) for j in range(len(b))]
    m.eq({j: 1 for j in b}, 1)
    for bj, tj in zip(b, t):
        m.row({tj: 1, bj: -1}, hi=0)
    xrow, yrow = {x: 1}, {y: 1}
    for j, (bj, tj) in enumerate(zip(b, t)):
        xrow[bj] = -nodes[j]
        xrow[tj] = -(nodes[j+1] - nodes[j])
        yrow[bj] = -values[j]
        yrow[tj] = -(values[j+1] - values[j])
    m.eq(xrow)
    m.eq(yrow)
    return y


def build(data, epsilon):
    m = Model()
    wells = data['wells']
    dv = data['decision_variables']
    q, r, d, clip, regime = {}, {}, {}, {}, {}
    for w in wells:
        lb, ub = ([dv['fixed'][w]]*2 if w in dv['fixed'] else dv['domains'][w])
        q[w] = m.var('q.'+w, lb, ub)
        r[w] = m.var('r.'+w)
    m.row({q[w]: 1 for w in wells}, hi=dv['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var('own.INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    own2_3 = add_pwl(m, 'own2.INJECT3', own3, data['pwl_functions']['own2_INJECT3'])
    Q2 = add_pwl(m, 'Q2', Q, data['pwl_functions']['Q2'])
    for w in wells:
        p = data['layer1_deficit_models'][w]
        if not p:
            m.eq({r[w]: 1, q[w]: -1})
            continue
        d[w] = m.var('deficit.'+w)
        terms = {d[w]: 1}
        rhs = p.get('intercept', 0) - p.get('own', 0)*4
        if 'own' in p:
            terms[q[w]] = -p['own']/20
        if 'Q' in p:
            terms[Q] = -p['Q']
        if 'own2' in p:
            terms[own2_3] = -p['own2']
        if 'Q2' in p:
            terms[Q2] = -p['Q2']
        m.eq(terms, rhs)
        lower, upper = data['deficit_bounds'][w]
        # These are formulation constants, not additional bounds on d or r.
        clip[w] = m.var('clip.'+w)
        regime[w] = m.var('regime.'+w, 0, 1, True)
        c, b, di = clip[w], regime[w], d[w]
        m.row({c: 1, di: -1}, lo=0)
        m.row({c: 1}, lo=0)
        m.row({c: 1, di: -1, b: -lower}, hi=-lower)
        m.row({c: 1, b: -upper}, hi=0)
        m.eq({r[w]: 1, q[w]: -1, c: 1})
    R = m.var('R')
    m.eq({R: 1, **{r[w]: -1 for w in wells}})
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = add_pwl(m, 'Z2', Z, data['pwl_functions']['Z2'])
    fopt, fwit = m.var('FOPT', cost=-1), m.var('FWIT')
    cf = data['layer2']['FOPT']['coefficients']
    # FOPT = intercept + sum beta_i (r_i-80)/20 + beta_Z2 Z2.
    frow = {fopt: 1, Z2: -cf['Z2']}
    for i, w in enumerate(wells, 1):
        frow[r[w]] = -cf[f'r{i}']/20
    m.eq(frow, cf['intercept'] - 4*sum(cf[f'r{i}'] for i in range(1, 9)))
    cw = data['layer2']['FWIT']['coefficients']
    m.eq({fwit: 1, Z: -cw['Z']}, cw['intercept'])
    m.row({fwit: 1}, hi=epsilon)
    return m, {'q': q, 'r': r, 'd': d, 'regime': regime, 'R': R,
               'Q': Q, 'Z': Z, 'FOPT': fopt, 'FWIT': fwit}


def interpolate(table, x):
    xs, ys = table['nodes'], table['values']
    if x < xs[0]-1e-6 or x > xs[-1]+1e-6:
        raise ValueError('PWL argument outside public node domain')
    for j in range(len(xs)-1):
        if x <= xs[j+1]+1e-9:
            t = (x-xs[j])/(xs[j+1]-xs[j])
            return ys[j]+t*(ys[j+1]-ys[j])
    return ys[-1]


def evaluate(data, q):
    wells = data['wells']
    Q = (sum(q.values())-600)/20
    pwl = data['pwl_functions']
    Q2 = interpolate(pwl['Q2'], Q)
    own3 = (q['INJECT3']-80)/20
    own2 = interpolate(pwl['own2_INJECT3'], own3)
    r, deficit = {}, {}
    for w in wells:
        p = data['layer1_deficit_models'][w]
        own = (q[w]-80)/20
        di = (p.get('intercept', 0) + p.get('own', 0)*own + p.get('Q', 0)*Q
              + p.get('own2', 0)*own2 + p.get('Q2', 0)*Q2)
        deficit[w] = di
        r[w] = q[w]-min(max(di, 0), q[w])
    R = sum(r.values())
    Z = (R-600)/20
    cf = data['layer2']['FOPT']['coefficients']
    FOPT = cf['intercept'] + sum(cf[f'r{i}']*(r[w]-80)/20 for i,w in enumerate(wells,1)) + cf['Z2']*interpolate(pwl['Z2'], Z)
    cw = data['layer2']['FWIT']['coefficients']
    FWIT = cw['intercept']+cw['Z']*Z
    return {'realized': r, 'R': R, 'FOPT': FOPT, 'FWIT': FWIT,
            'deficit': deficit, 'Q': Q, 'Z': Z}


def run(epsilon, time_limit=None):
    data = json.loads(PUBLIC.read_text())
    m, ix = build(data, epsilon)
    result = m.solve(time_limit)
    statuses = {0: 'optimal', 1: 'limit', 2: 'infeasible', 3: 'unbounded', 4: 'error'}
    out = {'status': statuses.get(result.status, 'error'), 'epsilon_FWIT': epsilon,
           'requested': None, 'realized': None, 'R': None, 'FOPT': None,
           'FWIT': None, 'solver_gap': None}
    if result.x is not None:
        x = result.x
        q = {w: float(x[j]) for w,j in ix['q'].items()}
        exact = evaluate(data, q)
        gap = getattr(result, 'mip_gap', None)
        out.update(requested=q, realized=exact['realized'], R=exact['R'],
                   FOPT=exact['FOPT'], FWIT=exact['FWIT'],
                   solver_gap=float(gap) if gap is not None and math.isfinite(gap) else None)
        out['regimes'] = {w: int(round(x[ix['regime'][w]])) if w in ix['regime'] else 0
                          for w in data['wells']}
        # Public-function recomputation guards against transcription/model mistakes.
        err = max([abs(exact[k]-x[ix[k]]) for k in ('R','FOPT','FWIT')] +
                  [abs(exact['realized'][w]-x[j]) for w,j in ix['r'].items()])
        if err > 1e-4 or exact['FWIT'] > epsilon + 1e-4:
            out['status'] = 'error'
            out['verification_error'] = err
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--epsilon', type=float, required=True)
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--time-limit', type=float)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error('--epsilon must be finite')
    try:
        result = run(args.epsilon, args.time_limit)
    except Exception as exc:
        result = {'status':'error', 'epsilon_FWIT': args.epsilon, 'requested':None,
                  'realized':None, 'R':None, 'FOPT':None, 'FWIT':None,
                  'solver_gap':None, 'error':str(exc)}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(result['status'])

if __name__ == '__main__':
    main()
