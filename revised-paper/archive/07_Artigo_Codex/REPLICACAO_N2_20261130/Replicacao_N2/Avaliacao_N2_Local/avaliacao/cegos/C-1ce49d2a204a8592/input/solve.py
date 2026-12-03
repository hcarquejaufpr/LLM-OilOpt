#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 model."""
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
        self.names, self.lower, self.upper, self.integral = [], [], [], []
        self.rows = []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integral.append(int(binary))
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append((dict(terms), lo, hi))

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, argument, table):
        """Disaggregated multiple-choice graph of continuous linear interpolation."""
        xs, ys = table['nodes'], table['values']
        value = self.var(name)
        b = [self.var(f'{name}_segment_{j}', binary=True) for j in range(len(xs)-1)]
        t = [self.var(f'{name}_fraction_{j}', lo=0, hi=1) for j in range(len(b))]
        self.eq({k: 1 for k in b}, 1)
        for bj, tj in zip(b, t):
            self.row({tj: 1, bj: -1}, hi=0)
        self.eq({argument: 1, **{bj: -xs[j] for j,bj in enumerate(b)},
                 **{tj: -(xs[j+1]-xs[j]) for j,tj in enumerate(t)}}, 0)
        self.eq({value: 1, **{bj: -ys[j] for j,bj in enumerate(b)},
                 **{tj: -(ys[j+1]-ys[j]) for j,tj in enumerate(t)}}, 0)
        return value

    def solve(self, objective):
        rr, cc, vv, lows, highs = [], [], [], [], []
        for i, (terms, lo, hi) in enumerate(self.rows):
            lows.append(lo); highs.append(hi)
            for j, a in terms.items():
                if a:
                    rr.append(i); cc.append(j); vv.append(a)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names)); c[objective] = -1
        return milp(c, integrality=np.array(self.integral),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix, lows, highs),
                    options={'mip_rel_gap': 1e-9})


def build(problem, epsilon):
    m = Model(); wells = problem['wells']; decision = problem['decision_variables']
    q = {}
    for w in wells:
        if w in decision['fixed']:
            fixed = decision['fixed'][w]
            q[w] = m.var('q_'+w, fixed, fixed)
        else:
            lo, hi = decision['domains'][w]
            q[w] = m.var('q_'+w, lo, hi)
    m.row({q[w]: 1 for w in wells}, hi=decision['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var('own_INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    tables = problem['pwl_functions']
    own2 = m.pwl('own2_INJECT3', own3, tables['own2_INJECT3'])
    Q2 = m.pwl('Q2', Q, tables['Q2'])
    r = {}; deficits = {}; clip_binary = {}
    for w in wells:
        params = problem['layer1_deficit_models'][w]
        if not params:
            r[w] = q[w]
            continue
        d = m.var('deficit_'+w); deficits[w] = d
        expression = {d: 1, Q: -params.get('Q', 0), q[w]: -params.get('own', 0)/20}
        if w == 'INJECT3':
            expression[own2] = -params['own2']; expression[Q2] = -params['Q2']
        # d = intercept + own*(q-80)/20 + Q*beta + PWL terms.
        m.eq(expression, params.get('intercept', 0)-4*params.get('own', 0))
        L, U = problem['deficit_bounds'][w]
        # A valid global d <= U < min(q) makes clip(d,0,q)=max(d,0).
        qmin = decision['fixed'].get(w, decision['domains'].get(w, [0])[0])
        if not U < qmin:
            raise ValueError(f'Cannot prove upper clipping inactive for {w}')
        u = m.var('positive_deficit_'+w)
        y = m.var('positive_branch_'+w, binary=True); clip_binary[w] = y
        m.row({u: 1, d: -1}, lo=0)         # u >= d
        m.row({u: 1}, lo=0)                # u >= 0
        m.row({u: 1, d: -1, y: -L}, hi=-L) # u <= d-L(1-y)
        m.row({u: 1, y: -U}, hi=0)         # u <= U*y
        r[w] = m.var('r_'+w)
        m.eq({r[w]: 1, q[w]: -1, u: 1}, 0)
    R = m.var('R'); m.eq({R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = m.var('Z'); m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl('Z2', Z, tables['Z2'])
    f = m.var('FOPT'); fc = problem['layer2']['FOPT']['coefficients']
    expr = {f: 1, Z2: -fc['Z2']}
    for i,w in enumerate(wells, 1):
        expr[r[w]] = -fc[f'r{i}']/20
    m.eq(expr, fc['intercept']-4*sum(fc[f'r{i}'] for i in range(1,len(wells)+1)))
    fw = m.var('FWIT'); wc = problem['layer2']['FWIT']['coefficients']
    m.eq({fw: 1, Z: -wc['Z']}, wc['intercept'])
    m.row({fw: 1}, hi=epsilon)
    regimes = {}
    if 'experimental_extension' in problem:
        ext = problem['experimental_extension']; threshold = ext['regime_threshold']
        for w in ext['wells']:
            lo,hi = decision['domains'][w]
            y = m.var('regime_'+w, binary=True); regimes[w] = y
            # y=0: q<=T; y=1: q>=T. Equality belongs to either branch.
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({regimes[w]: 1 for w in ext['wells']}, hi=ext['max_high_regimes'])
        m.row({q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])
    return m, q, r, R, f, fw, regimes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--epsilon', type=float, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error('epsilon must be finite')
    problem = json.loads((ROOT/'shared/problema_p2_public.json').read_text())
    model,q,r,R,f,fw,regimes = build(problem,args.epsilon)
    result = model.solve(f)
    if result.x is None or result.status != 0:
        payload = {'status': {1:'limit',2:'infeasible',3:'unbounded',4:'error'}.get(result.status,'error'),
                   'epsilon_FWIT':args.epsilon, 'message':str(result.message)}
        args.output.write_text(json.dumps(payload, indent=2)+'\n')
        raise SystemExit(f'Solver did not establish optimum: {result.message}')
    x = result.x; wells = problem['wells']
    payload = {'status':'optimal', 'epsilon_FWIT':args.epsilon,
               'requested':{w:float(x[q[w]]) for w in wells},
               'realized':{w:float(x[r[w]]) for w in wells},
               'R':float(x[R]), 'FOPT':float(x[f]), 'FWIT':float(x[fw]),
               'solver_gap':float(result.mip_gap)}
    if regimes:
        payload['regimes'] = {w:int(round(x[j])) for w,j in regimes.items()}
    args.output.write_text(json.dumps(payload,indent=2)+'\n')


if __name__ == '__main__':
    main()
