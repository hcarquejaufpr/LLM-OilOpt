#!/usr/bin/env python3
"""Exact disjunctive MILP for the local public P2 v3 specification."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

SPEC_PATH = Path(__file__).resolve().parent / 'shared' / 'problema_p2_public.json'

class Model:
    def __init__(self):
        self.names, self.lo, self.hi, self.integrality, self.obj = [], [], [], [], []
        self.rows, self.lbs, self.ubs = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, integer=False, objective=0):
        k = len(self.names)
        self.names.append(name); self.lo.append(lo); self.hi.append(hi)
        self.integrality.append(int(integer)); self.obj.append(objective)
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({k: v for k, v in terms.items() if v != 0})
        self.lbs.append(lo); self.ubs.append(hi)

    def eq(self, terms, rhs): self.row(terms, rhs, rhs)

    def pwl(self, key, argument, nodes, values):
        """One active closed segment; t_j in [0,b_j]."""
        f = self.var('PWL_' + key)
        bs, ts = [], []
        for j in range(len(nodes)-1):
            b = self.var(f'{key}_segment_{j}', 0, 1, True)
            t = self.var(f'{key}_fraction_{j}', 0, 1)
            self.row({t: 1, b: -1}, hi=0)
            bs.append(b); ts.append(t)
        self.eq({b: 1 for b in bs}, 1)
        xrow = {argument: 1}
        frow = {f: 1}
        for j, (b,t) in enumerate(zip(bs,ts)):
            xrow[b] = -nodes[j]; xrow[t] = -(nodes[j+1]-nodes[j])
            frow[b] = -values[j]; frow[t] = -(values[j+1]-values[j])
        self.eq(xrow, 0); self.eq(frow, 0)
        return f

    def solve(self):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items(): rr.append(i); cc.append(j); vv.append(v)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.array(self.obj), integrality=np.array(self.integrality),
                    bounds=Bounds(self.lo, self.hi),
                    constraints=LinearConstraint(a, self.lbs, self.ubs),
                    options={'mip_rel_gap': 1e-9})


def build(spec, epsilon):
    m = Model()
    wells = spec['wells']
    fixed = spec['decision_variables']['fixed']
    domains = spec['decision_variables']['domains']
    q = {w: m.var('q_'+w, *( [fixed[w], fixed[w]] if w in fixed else domains[w])) for w in wells}
    m.row({q[w]: 1 for w in wells}, hi=spec['decision_variables']['capacity_requested'])
    Q = m.var('Q'); m.eq({Q: 1, **{q[w]: -1/20 for w in wells}}, -30)
    own = {w: m.var('own_'+w) for w in wells}
    for w in wells: m.eq({own[w]: 1, q[w]: -1/20}, -4)
    p = spec['pwl_functions']
    own2 = m.pwl('own2_INJECT3', own['INJECT3'], **{k:p['own2_INJECT3'][k] for k in ('nodes','values')})
    Q2 = m.pwl('Q2', Q, p['Q2']['nodes'], p['Q2']['values'])
    d, r = {}, {}
    for w in wells:
        d[w] = m.var('deficit_'+w)
        coeff = spec['layer1_deficit_models'][w]
        row = {d[w]: 1}
        if 'own' in coeff: row[own[w]] = -coeff['own']
        if 'Q' in coeff: row[Q] = -coeff['Q']
        if 'own2' in coeff: row[own2] = -coeff['own2']
        if 'Q2' in coeff: row[Q2] = -coeff['Q2']
        m.eq(row, coeff.get('intercept',0))
        r[w] = m.var('r_'+w)
        if not coeff:
            m.eq({r[w]: 1, q[w]: -1}, 0)
        else:
            c = m.var('clipped_'+w)
            z = m.var('deficit_positive_'+w, 0, 1, True)
            L, U = spec['deficit_bounds'][w]
            # Bounds appear as Big-M coefficients only, never as variable bounds.
            m.row({c: 1, d[w]: -1}, lo=0)
            m.row({c: 1}, lo=0)
            m.row({c: 1, d[w]: -1, z: -L}, hi=-L)
            m.row({c: 1, z: -U}, hi=0)
            m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)
    Z = m.var('Z'); m.eq({Z: 1, **{r[w]: -1/20 for w in wells}}, -30)
    Z2 = m.pwl('Z2', Z, p['Z2']['nodes'], p['Z2']['values'])
    real = {w: m.var('real_'+w) for w in wells}
    for w in wells: m.eq({real[w]: 1, r[w]: -1/20}, -4)
    FOPT = m.var('FOPT', objective=-1)
    fc = spec['layer2']['FOPT']['coefficients']
    m.eq({FOPT: 1, Z2: -fc['Z2'], **{real[w]: -fc['r'+str(i+1)] for i,w in enumerate(wells)}}, fc['intercept'])
    FWIT = m.var('FWIT')
    wc = spec['layer2']['FWIT']['coefficients']
    m.eq({FWIT: 1, Z: -wc['Z']}, wc['intercept'])
    m.row({FWIT: 1}, hi=epsilon)
    ext = spec['experimental_extension']
    regimes = {}
    for w in ext['wells']:
        y = m.var('regime_'+w, 0, 1, True)
        regimes[w] = y
        lower, upper = domains[w]
        threshold = ext['regime_threshold']
        # y=0: q<=threshold; y=1: q>=threshold.
        m.row({q[w]: 1, y: -(upper-threshold)}, hi=threshold)
        m.row({q[w]: 1, y: -(threshold-lower)}, lo=lower)
    m.row({regimes[w]:1 for w in ext['wells']}, hi=ext['max_high_regimes'])
    m.row({q[w]:1 for w in ext['wells']}, hi=ext['group_capacity'])
    return m, q, r, regimes, FOPT, FWIT


def interp(x, nodes, values):
    for j in range(len(nodes)-1):
        if nodes[j]-1e-7 <= x <= nodes[j+1]+1e-7:
            t = (x-nodes[j])/(nodes[j+1]-nodes[j])
            return values[j]+t*(values[j+1]-values[j])
    raise ValueError('argument outside public interpolation nodes')


def verify(spec, out):
    q = out['requested']; r = out['realized']; y = out['regimes']; p = spec['pwl_functions']
    fixed = spec['decision_variables']['fixed']
    domains = spec['decision_variables']['domains']
    for w in spec['wells']:
        lower, upper = (fixed[w], fixed[w]) if w in fixed else domains[w]
        if not lower-1e-6 <= q[w] <= upper+1e-6:
            raise ValueError('requested domain mismatch: '+w)
    if abs(out['R']-sum(r.values()))>1e-6:
        raise ValueError('total realized rate mismatch')
    Q = (sum(q.values())-600)/20
    def pw(key, x): return interp(x, p[key]['nodes'], p[key]['values'])
    ds = {}
    for w in spec['wells']:
        c = spec['layer1_deficit_models'][w]
        own = (q[w]-80)/20
        ds[w] = (c.get('intercept',0)+c.get('own',0)*own+c.get('Q',0)*Q+
                 c.get('own2',0)*(pw('own2_INJECT3',own) if 'own2' in c else 0)+
                 c.get('Q2',0)*(pw('Q2',Q) if 'Q2' in c else 0))
        expected = q[w]-min(q[w],max(0,ds[w]))
        if abs(expected-r[w])>1e-5: raise ValueError('realized rate mismatch: '+w)
    Z = (sum(r.values())-600)/20
    fc = spec['layer2']['FOPT']['coefficients']; wc=spec['layer2']['FWIT']['coefficients']
    f = fc['intercept']+sum(fc['r'+str(i+1)]*(r[w]-80)/20 for i,w in enumerate(spec['wells']))+fc['Z2']*pw('Z2',Z)
    fw = wc['intercept']+wc['Z']*Z
    checks = {'FOPT_residual':out['FOPT']-f,'FWIT_residual':out['FWIT']-fw,
              'capacity_requested_slack':spec['decision_variables']['capacity_requested']-sum(q.values()),
              'epsilon_slack':out['epsilon_FWIT']-fw,
              'group_capacity_slack':spec['experimental_extension']['group_capacity']-sum(q[w] for w in y),
              'max_high_regimes_slack':spec['experimental_extension']['max_high_regimes']-sum(y.values())}
    if abs(checks['FOPT_residual'])>1e-4 or abs(checks['FWIT_residual'])>1e-4: raise ValueError('layer 2 mismatch')
    if min(v for k,v in checks.items() if k.endswith('_slack')) < -1e-5: raise ValueError('constraint violation')
    threshold=spec['experimental_extension']['regime_threshold']
    for w in y:
        if (y[w]==0 and q[w]>threshold+1e-6) or (y[w]==1 and q[w]<threshold-1e-6):
            raise ValueError('regime mismatch: '+w)
    return checks


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--epsilon',type=float,required=True)
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args()
    if not math.isfinite(args.epsilon): ap.error('epsilon must be finite')
    spec=json.loads(SPEC_PATH.read_text())
    m,q,r,regimes,FOPT,FWIT=build(spec,args.epsilon)
    sol=m.solve()
    status={0:'optimal',1:'limit_reached',2:'infeasible',3:'unbounded',4:'solver_error'}.get(sol.status,'solver_error')
    out={'status':status,'epsilon_FWIT':args.epsilon,'requested':None,'realized':None,
         'R':None,'FOPT':None,'FWIT':None,'solver_gap':None,'regimes':None}
    if sol.x is not None:
        x=sol.x
        out.update(requested={w:float(x[i]) for w,i in q.items()},
                   realized={w:float(x[i]) for w,i in r.items()},
                   R=float(sum(x[i] for i in r.values())), FOPT=float(x[FOPT]),
                   FWIT=float(x[FWIT]), solver_gap=float(sol.mip_gap) if sol.mip_gap is not None else None,
                   regimes={w:int(round(x[i])) for w,i in regimes.items()})
        if status=='optimal': out['verification']=verify(spec,out)
    args.output.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'status':status,'output':str(args.output),'solver_message':sol.message}))
    return 0 if status=='optimal' else 2

if __name__=='__main__': sys.exit(main())
