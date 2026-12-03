#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 problem (including experimental extension)."""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'shared' / 'problema_p2_public.json'


class Builder:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer, self.cost = [], [], [], [], []
        self.rows, self.lb, self.ub = [], [], []

    def var(self, name, lb=-np.inf, ub=np.inf, binary=False, cost=0.0):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(lb if not binary else 0.0)
        self.upper.append(ub if not binary else 1.0)
        self.integer.append(1 if binary else 0)
        self.cost.append(cost)
        return i

    def row(self, coeff, lb=-np.inf, ub=np.inf):
        self.rows.append(coeff)
        self.lb.append(lb)
        self.ub.append(ub)

    def eq(self, coeff, rhs):
        self.row(coeff, rhs, rhs)

    def pwl(self, name, x, nodes, values):
        if len(nodes) != len(values) or len(nodes) < 2 or any(b <= a for a, b in zip(nodes, nodes[1:])):
            raise ValueError(f'Invalid PWL nodes: {name}')
        y = self.var(name + '_value', min(values), max(values))
        seg = [self.var(f'{name}_segment_{j}', binary=True) for j in range(len(nodes)-1)]
        delta = [self.var(f'{name}_fraction_{j}', 0, 1) for j in range(len(seg))]
        self.eq({i: 1 for i in seg}, 1)
        for s, t in zip(seg, delta):
            self.row({t: 1, s: -1}, ub=0)
        self.eq({x: 1, **{s: -nodes[j] for j, s in enumerate(seg)},
                 **{t: -(nodes[j+1]-nodes[j]) for j, t in enumerate(delta)}}, 0)
        self.eq({y: 1, **{s: -values[j] for j, s in enumerate(seg)},
                 **{t: -(values[j+1]-values[j]) for j, t in enumerate(delta)}}, 0)
        return y

    def solve(self):
        rr, cc, vv = [], [], []
        for row_i, row in enumerate(self.rows):
            for col_i, val in row.items():
                if val:
                    rr.append(row_i); cc.append(col_i); vv.append(val)
        a = coo_array((np.asarray(vv, dtype=float),
                       (np.asarray(rr, dtype=np.int32), np.asarray(cc, dtype=np.int32))),
                      shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.asarray(self.cost), integrality=np.asarray(self.integer, dtype=np.int32),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(a, self.lb, self.ub),
                    options={'mip_rel_gap': 1e-9})


def build(problem, epsilon):
    b = Builder()
    wells = problem['wells']
    domains = problem['decision_variables']['domains']
    q = {}
    for w in wells:
        if w in problem['decision_variables']['fixed']:
            v = problem['decision_variables']['fixed'][w]
            q[w] = b.var('q_' + w, v, v)
        else:
            lo, hi = domains[w]
            q[w] = b.var('q_' + w, lo, hi)
    b.row({i: 1 for i in q.values()}, ub=problem['decision_variables']['capacity_requested'])
    Q = b.var('Q')
    b.eq({Q: 20, **{i: -1 for i in q.values()}}, -600)
    own = {}
    for w in wells:
        own[w] = b.var('own_' + w)
        b.eq({own[w]: 20, q[w]: -1}, -80)
    pw = problem['pwl_functions']
    own2 = b.pwl('own2_INJECT3', own['INJECT3'], **{k: pw['own2_INJECT3'][k] for k in ('nodes','values')})
    Q2 = b.pwl('Q2', Q, **{k: pw['Q2'][k] for k in ('nodes','values')})

    r, deficit, clipped = {}, {}, {}
    for w in wells:
        co = problem['layer1_deficit_models'][w]
        if not co:
            r[w] = b.var('r_' + w)
            b.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d = b.var('deficit_' + w)
        deficit[w] = d
        expr = {d: 1}
        for feature, idx in [('Q', Q), ('own', own[w]), ('Q2', Q2), ('own2', own2)]:
            if feature in co:
                expr[idx] = expr.get(idx, 0) - co[feature]
        b.eq(expr, co.get('intercept', 0))
        L, U = problem['deficit_bounds'][w]
        qmin = problem['decision_variables']['fixed'].get(w, domains.get(w, [None])[0])
        if not (L <= 0 <= U and U < qmin):
            raise ValueError(f'Cannot validate exact clipping Big-M for {w}')
        # t=max(d,0). Since U<qmin<=q, min(t,q)=t for the full original domain.
        t = b.var('clipped_' + w, 0, U)
        clipped[w] = t
        z = b.var('positive_deficit_' + w, binary=True)
        b.row({t: 1, d: -1}, lb=0)
        b.row({t: 1, d: -1, z: -L}, ub=-L)
        b.row({t: 1, z: -U}, ub=0)
        r[w] = b.var('r_' + w)
        b.eq({r[w]: 1, q[w]: -1, t: 1}, 0)

    extension = problem.get('experimental_extension')
    regimes = {}
    if extension:
        ws = extension['wells']; threshold = extension['regime_threshold']
        for w in ws:
            y = b.var('regime_' + w, binary=True)
            regimes[w] = y
            lo, hi = domains[w]
            # y=0: q<=threshold; y=1: q>=threshold. Equality belongs to both.
            b.row({q[w]: 1, y: -(hi-threshold)}, ub=threshold)
            b.row({q[w]: 1, y: -(threshold-lo)}, lb=lo)
        b.row({regimes[w]: 1 for w in ws}, ub=extension['max_high_regimes'])
        b.row({q[w]: 1 for w in ws}, ub=extension['group_capacity'])

    Z = b.var('Z')
    b.eq({Z: 20, **{i: -1 for i in r.values()}}, -600)
    Z2 = b.pwl('Z2', Z, **{k: pw['Z2'][k] for k in ('nodes','values')})
    f = problem['layer2']['FOPT']['coefficients']
    FOPT = b.var('FOPT', cost=-1)
    fexpr = {FOPT: 1, Z2: -f['Z2']}
    for j, w in enumerate(wells, 1):
        fexpr[r[w]] = -f[f'r{j}']/20
    b.eq(fexpr, f['intercept'] - sum(f[f'r{j}']*4 for j in range(1, 9)))
    fw = problem['layer2']['FWIT']['coefficients']
    FWIT = b.var('FWIT')
    b.eq({FWIT: 1, Z: -fw['Z']}, fw['intercept'])
    b.row({FWIT: 1}, ub=epsilon)
    return b, {'q': q, 'r': r, 'regimes': regimes, 'FOPT': FOPT, 'FWIT': FWIT, 'Z': Z}


def direct(problem, requested):
    wells = problem['wells']; qsum = sum(requested.values()); Q = (qsum-600)/20
    def interp(key, x):
        p = problem['pwl_functions'][key]; xs = p['nodes']; ys = p['values']
        for j in range(len(xs)-1):
            if xs[j]-1e-8 <= x <= xs[j+1]+1e-8:
                t = (x-xs[j])/(xs[j+1]-xs[j])
                return ys[j] + t*(ys[j+1]-ys[j])
        raise ValueError(f'{key} argument outside public nodes: {x}')
    Q2 = interp('Q2', Q); realized = {}
    for w in wells:
        co = problem['layer1_deficit_models'][w]; own = (requested[w]-80)/20
        d = (co.get('intercept',0) + co.get('own',0)*own + co.get('Q',0)*Q
             + co.get('own2',0)*(interp('own2_INJECT3',own) if 'own2' in co else 0)
             + co.get('Q2',0)*Q2)
        realized[w] = requested[w] - min(max(d,0),requested[w])
    R = sum(realized.values()); Z = (R-600)/20
    f = problem['layer2']['FOPT']['coefficients']
    FOPT = f['intercept'] + sum(f[f'r{j}']*(realized[w]-80)/20 for j,w in enumerate(wells,1)) + f['Z2']*interp('Z2', Z)
    fw = problem['layer2']['FWIT']['coefficients']
    FWIT = fw['intercept'] + fw['Z']*Z
    return realized, R, FOPT, FWIT


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = {'status': 'error', 'epsilon_FWIT': args.epsilon, 'requested': None,
              'realized': None, 'R': None, 'FOPT': None, 'FWIT': None, 'solver_gap': None}
    try:
        if not math.isfinite(args.epsilon):
            raise ValueError('epsilon must be finite')
        problem = json.loads(DATA.read_text())
        b, idx = build(problem, args.epsilon)
        sol = b.solve()
        result['status'] = {0:'optimal', 1:'limit', 2:'infeasible', 3:'unbounded'}.get(sol.status,'error')
        result['solver_gap'] = float(sol.mip_gap) if getattr(sol,'mip_gap',None) is not None else None
        if sol.x is not None:
            requested = {w: float(sol.x[i]) for w,i in idx['q'].items()}
            realized, R, FOPT, FWIT = direct(problem, requested)
            result.update(requested=requested, realized=realized, R=R, FOPT=FOPT, FWIT=FWIT)
            if idx['regimes']:
                result['regimes'] = {w:int(round(sol.x[i])) for w,i in idx['regimes'].items()}
            residual = max(abs(realized[w]-sol.x[idx['r'][w]]) for w in requested)
            residual = max(residual, abs(FOPT-sol.x[idx['FOPT']]), abs(FWIT-sol.x[idx['FWIT']]))
            if residual > 1e-4 or FWIT > args.epsilon+1e-4:
                raise RuntimeError(f'direct evaluation mismatch or epsilon violation: {residual}')
    except Exception as exc:
        result['status'] = 'error'
        result['error'] = str(exc)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    if result['status'] != 'optimal':
        print(result.get('error',result['status']),file=sys.stderr)
        return 1
    return 0

if __name__ == '__main__':
    sys.exit(main())
