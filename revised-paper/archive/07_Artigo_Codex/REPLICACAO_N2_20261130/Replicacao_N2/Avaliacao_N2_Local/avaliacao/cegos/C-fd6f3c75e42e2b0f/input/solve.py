#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 problem and its experimental extension."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

DATA = Path(__file__).resolve().parent / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.names, self.lo, self.hi, self.integer = [], [], [], []
        self.rows, self.lb, self.ub = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, integer=False):
        k = len(self.names)
        self.names.append(name)
        self.lo.append(lo)
        self.hi.append(hi)
        self.integer.append(int(integer))
        return k

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append(terms)
        self.lb.append(lo)
        self.ub.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                if value:
                    ii.append(i); jj.append(j); vv.append(value)
        matrix = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -0.001
        return milp(c, integrality=np.array(self.integer), bounds=Bounds(self.lo, self.hi),
                    constraints=LinearConstraint(matrix, self.lb, self.ub),
                    options={'mip_rel_gap': 1e-10})


def pwl(m, label, x, nodes, values):
    """Exact union of consecutive line segments, including shared endpoints."""
    f = m.var(label)
    lam = [m.var(f'{label}_lambda_{j}', 0, 1) for j in range(len(nodes))]
    seg = [m.var(f'{label}_segment_{j}', 0, 1, True) for j in range(len(nodes)-1)]
    m.eq({k: 1 for k in lam}, 1)
    m.eq({k: 1 for k in seg}, 1)
    m.eq({x: 1, **{k: -v for k, v in zip(lam, nodes)}}, 0)
    m.eq({f: 1, **{k: -v for k, v in zip(lam, values)}}, 0)
    for j, l in enumerate(lam):
        terms = {l: 1}
        if j: terms[seg[j-1]] = -1
        if j < len(seg): terms[seg[j]] = -1
        m.row(terms, hi=0)
    return f


def build(data, epsilon):
    m = Model()
    names = data['wells']
    fixed = data['decision_variables']['fixed']
    domains = data['decision_variables']['domains']
    q = {n: m.var('q_'+n, *( (fixed[n], fixed[n]) if n in fixed else domains[n])) for n in names}
    r = {n: m.var('r_'+n) for n in names}
    m.row({q[n]: 1 for n in names}, hi=data['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    Z = m.var('Z')
    m.eq({Q: 1, **{q[n]: -0.05 for n in names}}, -30)
    m.eq({Z: 1, **{r[n]: -0.05 for n in names}}, -30)
    own3 = m.var('own_INJECT3')
    m.eq({own3: 1, q['INJECT3']: -0.05}, -4)
    p = data['pwl_functions']
    own2 = pwl(m, 'own2_INJECT3', own3, p['own2_INJECT3']['nodes'], p['own2_INJECT3']['values'])
    Q2 = pwl(m, 'Q2', Q, p['Q2']['nodes'], p['Q2']['values'])
    Z2 = pwl(m, 'Z2', Z, p['Z2']['nodes'], p['Z2']['values'])
    deficit = {}
    for n in names:
        coeff = data['layer1_deficit_models'][n]
        if not coeff:
            m.eq({r[n]: 1, q[n]: -1}, 0)
            continue
        d = m.var('deficit_'+n)
        deficit[n] = d
        terms = {d: 1, Q: -coeff.get('Q', 0)}
        if 'own' in coeff:
            own = m.var('own_'+n)
            m.eq({own: 1, q[n]: -0.05}, -4)
            terms[own] = -coeff['own']
        if 'own2' in coeff: terms[own2] = -coeff['own2']
        if 'Q2' in coeff: terms[Q2] = -coeff['Q2']
        m.eq(terms, coeff.get('intercept', 0))
        L, U = data['deficit_bounds'][n]
        assert L <= 0 <= U and U < (fixed[n] if n in fixed else domains[n][0]), n
        v = m.var('clip_'+n, 0)
        b = m.var('positive_deficit_'+n, 0, 1, True)
        # v=max(0,d); d<q throughout the domain, hence clip(d,0,q)=v.
        m.row({v: 1, d: -1}, lo=0)
        m.row({v: 1, b: -U}, hi=0)
        m.row({v: 1, d: -1, b: -L}, hi=-L)
        m.eq({r[n]: 1, q[n]: -1, v: 1}, 0)
    ext = data.get('experimental_extension')
    regimes = {}
    if ext:
        threshold = ext['regime_threshold']
        for n in ext['wells']:
            y = m.var('regime_'+n, 0, 1, True)
            regimes[n] = y
            qlo, qhi = domains[n]
            m.row({q[n]: 1, y: -(qhi-threshold)}, hi=threshold)
            m.row({q[n]: 1, y: -(threshold-qlo)}, lo=qlo)
        m.row({regimes[n]: 1 for n in ext['wells']}, hi=ext['max_high_regimes'])
        m.row({q[n]: 1 for n in ext['wells']}, hi=ext['group_capacity'])
    fc = data['layer2']['FOPT']['coefficients']
    F = m.var('FOPT')
    terms = {F: 1, Z2: -fc['Z2']}
    for i, n in enumerate(names, 1): terms[r[n]] = -fc[f'r{i}']/20
    m.eq(terms, fc['intercept'] - 4*sum(fc[f'r{i}'] for i in range(1, 9)))
    wc = data['layer2']['FWIT']['coefficients']
    W = m.var('FWIT')
    m.eq({W: 1, Z: -wc['Z']}, wc['intercept'])
    m.row({W: 1}, hi=epsilon)
    return m, q, r, regimes, F, W, Z, deficit


def interpolate(x, nodes, values):
    for j in range(len(nodes)-1):
        if nodes[j]-1e-7 <= x <= nodes[j+1]+1e-7:
            t = (x-nodes[j])/(nodes[j+1]-nodes[j])
            return values[j] + t*(values[j+1]-values[j])
    raise ValueError(f'PWL argument outside public nodes: {x}')


def independently_evaluate(data, requested):
    names = data['wells']
    Q = (sum(requested.values())-600)/20
    p = data['pwl_functions']
    q2 = interpolate(Q, p['Q2']['nodes'], p['Q2']['values'])
    realized = {}
    for n in names:
        c = data['layer1_deficit_models'][n]
        own = (requested[n]-80)/20
        d = c.get('intercept',0)+c.get('own',0)*own+c.get('Q',0)*Q
        if 'own2' in c: d += c['own2']*interpolate(own,p['own2_INJECT3']['nodes'],p['own2_INJECT3']['values'])
        if 'Q2' in c: d += c['Q2']*q2
        realized[n] = requested[n]-min(max(d,0),requested[n])
    Z = (sum(realized.values())-600)/20
    z2 = interpolate(Z,p['Z2']['nodes'],p['Z2']['values'])
    fc = data['layer2']['FOPT']['coefficients']
    F = fc['intercept']+sum(fc[f'r{i}']*(realized[n]-80)/20 for i,n in enumerate(names,1))+fc['Z2']*z2
    wc = data['layer2']['FWIT']['coefficients']
    W = wc['intercept']+wc['Z']*Z
    return realized,F,W


def run(epsilon):
    data = json.loads(DATA.read_text())
    if not math.isfinite(epsilon): raise ValueError('epsilon must be finite')
    m,q,r,reg,F,W,Z,deficit = build(data,epsilon)
    result = m.solve(F)
    status = {0:'optimal',1:'limit_reached',2:'infeasible',3:'unbounded',4:'solver_error'}.get(result.status,'solver_error')
    output = {'status':status,'epsilon_FWIT':epsilon,'requested':None,'realized':None,
              'R':None,'FOPT':None,'FWIT':None,'solver_gap':None}
    if result.x is not None:
        x = result.x
        requested = {n:float(x[k]) for n,k in q.items()}
        realized = {n:float(x[k]) for n,k in r.items()}
        check_r,check_f,check_w = independently_evaluate(data,requested)
        err = max([abs(realized[n]-check_r[n]) for n in q]+[abs(x[F]-check_f),abs(x[W]-check_w)])
        if err > 1e-4 or x[W] > epsilon+1e-4:
            output['status'] = 'verification_error'
            output['verification_max_abs_error'] = float(err)
        output.update(requested=requested,realized=realized,R=float(sum(realized.values())),
                      FOPT=float(x[F]),FWIT=float(x[W]),
                      solver_gap=float(result.mip_gap) if getattr(result,'mip_gap',None) is not None else None)
        if reg: output['regimes'] = {n:int(round(x[k])) for n,k in reg.items()}
    output['solver_message'] = result.message
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon',required=True,type=float)
    parser.add_argument('--output',required=True)
    args = parser.parse_args()
    try:
        result = run(args.epsilon)
    except Exception as exc:
        result = {'status':'error','epsilon_FWIT':args.epsilon if math.isfinite(args.epsilon) else None,'requested':None,'realized':None,
                  'R':None,'FOPT':None,'FWIT':None,'solver_gap':None,'error':str(exc)}
    Path(args.output).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    if result['status'] != 'optimal': sys.exit(1)


if __name__ == '__main__': main()
