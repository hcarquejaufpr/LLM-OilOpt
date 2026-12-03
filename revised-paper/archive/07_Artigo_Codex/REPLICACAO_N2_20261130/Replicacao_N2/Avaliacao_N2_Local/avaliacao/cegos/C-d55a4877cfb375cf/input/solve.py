#!/usr/bin/env python3
"""Exact graph MILP for the local public P2 instance (SciPy/HiGHS)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

SOURCE = Path(__file__).resolve().parent / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer, self.obj = [], [], [], [], []
        self.rows = []

    def var(self, name, lower=-math.inf, upper=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lower)
        self.ub.append(1 if binary else upper)
        self.integer.append(1 if binary else 0)
        self.obj.append(0.)
        return k

    def row(self, terms, lower=-math.inf, upper=math.inf):
        self.rows.append((terms, lower, upper))

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, nodes, values):
        """One selected segment; interpolation is exact, including shared nodes."""
        f = self.var(name, min(values), max(values))
        b = [self.var(f'{name}_segment_{j}', binary=True) for j in range(len(nodes)-1)]
        t = [self.var(f'{name}_fraction_{j}', 0, 1) for j in range(len(b))]
        self.eq({v: 1 for v in b}, 1)
        for tj, bj in zip(t, b):
            self.row({tj: 1, bj: -1}, upper=0)
        xt = {x: 1}
        ft = {f: 1}
        for j, (bj, tj) in enumerate(zip(b, t)):
            xt[bj] = -nodes[j]
            xt[tj] = -(nodes[j+1]-nodes[j])
            ft[bj] = -values[j]
            ft[tj] = -(values[j+1]-values[j])
        self.eq(xt, 0)
        self.eq(ft, 0)
        return f

    def solve(self):
        ri, ci, vv, lo, hi = [], [], [], [], []
        for k, (terms, lower, upper) in enumerate(self.rows):
            for col, value in terms.items():
                if value:
                    ri.append(k); ci.append(col); vv.append(value)
            lo.append(lower); hi.append(upper)
        A = coo_matrix((vv, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.array(self.obj), integrality=np.array(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(A, lo, hi),
                    options={'mip_rel_gap': 1e-9})


def build(p, epsilon):
    m = Model()
    wells = p['wells']
    domains = p['decision_variables']['domains']
    q = {}
    for w in wells:
        low, high = ([p['decision_variables']['fixed'][w]]*2 if w in p['decision_variables']['fixed'] else domains[w])
        q[w] = m.var('q_'+w, low, high)
    m.row({q[w]: 1 for w in wells}, upper=p['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own = {}
    for w in wells:
        own[w] = m.var('own_'+w)
        m.eq({own[w]: 20, q[w]: -1}, -80)
    pwl = p['pwl_functions']
    own2 = m.pwl('own2_INJECT3', own['INJECT3'], **{k: pwl['own2_INJECT3'][k] for k in ('nodes','values')})
    Q2 = m.pwl('Q2', Q, pwl['Q2']['nodes'], pwl['Q2']['values'])
    deficit, r = {}, {}
    for w in wells:
        d = deficit[w] = m.var('deficit_'+w)
        coef = p['layer1_deficit_models'][w]
        terms = {d: 1}
        for key, v in coef.items():
            if key == 'intercept': continue
            idx = {'own':own[w], 'Q':Q, 'own2':own2, 'Q2':Q2}[key]
            terms[idx] = terms.get(idx, 0) - v
        m.eq(terms, coef.get('intercept', 0))
        # Public bounds are valid over the original feasible set and used only
        # for Big-M. Their upper endpoints lie strictly below min(q_i), so
        # clip(d,0,q_i) equals max(d,0) throughout the feasible set.
        L, U = p['deficit_bounds'][w]
        L -= 1e-7; U += 1e-7
        if w in domains and U >= domains[w][0]:
            raise ValueError('Cannot simplify clipping for '+w)
        if w in p['decision_variables']['fixed'] and U >= p['decision_variables']['fixed'][w]:
            raise ValueError('Cannot simplify clipping for '+w)
        c = m.var('clip_'+w, 0)
        h = m.var('positive_'+w, binary=True)
        m.row({c: 1, d: -1}, lower=0)
        m.row({c: 1, d: -1, h: -L}, upper=-L) # c <= d - L(1-h)
        m.row({c: 1, h: -U}, upper=0)          # c <= U h
        r[w] = m.var('r_'+w, 0)
        m.eq({r[w]:1, q[w]:-1, c:1}, 0)
    Z = m.var('Z')
    m.eq({Z:20, **{r[w]:-1 for w in wells}}, -600)
    Z2 = m.pwl('Z2', Z, pwl['Z2']['nodes'], pwl['Z2']['values'])
    fopt = m.var('FOPT_scaled')
    cf = p['layer2']['FOPT']['coefficients']
    terms = {fopt: 1, Z2: -cf['Z2']/1e5}
    for i,w in enumerate(wells,1):
        terms[r[w]] = -cf['r'+str(i)]/(20*1e5)
    intercept = (cf['intercept'] - sum(cf['r'+str(i)]*4 for i in range(1,9)))/1e5
    m.eq(terms, intercept)
    fwit = m.var('FWIT_scaled')
    cw = p['layer2']['FWIT']['coefficients']
    m.eq({fwit:1, Z:-cw['Z']/1e6}, cw['intercept']/1e6)
    m.row({fwit:1}, upper=epsilon/1e6)
    m.obj[fopt] = -1
    regimes = {}
    ext = p.get('experimental_extension')
    if ext:
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            y = regimes[w] = m.var('regime_'+w, binary=True)
            high = domains[w][1]; low = domains[w][0]
            # y=0 => q<=T; y=1 => q>=T; equality belongs to both.
            m.row({q[w]:1, y:-(high-threshold)}, upper=threshold)
            m.row({q[w]:1, y:-(threshold-low)}, lower=low)
        m.row({regimes[w]:1 for w in ext['wells']}, upper=ext['max_high_regimes'])
        m.row({q[w]:1 for w in ext['wells']}, upper=ext['group_capacity'])
    return m, q, r, regimes, fopt, fwit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--epsilon', required=True, type=float)
    ap.add_argument('--output', required=True)
    args = ap.parse_args()
    out = {'status':'error', 'epsilon_FWIT':args.epsilon, 'requested':None,
           'realized':None, 'R':None, 'FOPT':None, 'FWIT':None, 'solver_gap':None}
    try:
        if not math.isfinite(args.epsilon): raise ValueError('epsilon must be finite')
        p = json.loads(SOURCE.read_text())
        m,q,r,regimes,fo,fw = build(p,args.epsilon)
        result = m.solve()
        out['status'] = {0:'optimal',1:'limit',2:'infeasible',3:'unbounded',4:'error'}.get(result.status,'error')
        out['solver_gap'] = float(result.mip_gap) if getattr(result,'mip_gap',None) is not None else None
        if result.x is not None:
            x = result.x
            out['requested'] = {w:float(x[k]) for w,k in q.items()}
            out['realized'] = {w:float(x[k]) for w,k in r.items()}
            out['R'] = sum(out['realized'].values())
            out['FOPT'] = float(1e5*x[fo])
            out['FWIT'] = float(1e6*x[fw])
            if regimes: out['regimes'] = {w:int(round(x[k])) for w,k in regimes.items()}
        elif regimes: out['regimes'] = None
        out['solver_message'] = str(result.message)
    except Exception as exc:
        out['error'] = f'{type(exc).__name__}: {exc}'
    Path(args.output).write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    if out['status'] == 'error': raise SystemExit(1)


if __name__ == '__main__': main()
