#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 mathematical problem (SciPy/HiGHS)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

SPEC = json.loads((Path(__file__).resolve().parent / 'shared/problema_p2_public.json').read_text())


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer, self.obj = [], [], [], [], []
        self.rows, self.cols, self.data, self.row_lb, self.row_ub = [], [], [], [], []

    def var(self, name, lb=-np.inf, ub=np.inf, binary=False):
        j = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lb)
        self.ub.append(1 if binary else ub)
        self.integer.append(1 if binary else 0)
        self.obj.append(0.0)
        return j

    def row(self, terms, lo=-np.inf, hi=np.inf):
        k = len(self.row_lb)
        for j, a in terms.items():
            if a:
                self.rows.append(k); self.cols.append(j); self.data.append(a)
        self.row_lb.append(lo); self.row_ub.append(hi)

    def eq(self, terms, rhs=0):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, points):
        nodes, vals = points['nodes'], points['values']
        assert len(nodes) == len(vals) and all(v > u for u, v in zip(nodes, nodes[1:]))
        y = self.var('pwl_' + name, min(vals), max(vals))
        b = [self.var(f'{name}_segment_{s}', binary=True) for s in range(len(nodes)-1)]
        t = [self.var(f'{name}_fraction_{s}', 0, 1) for s in range(len(b))]
        self.eq({j: 1 for j in b}, 1)
        for ts, bs in zip(t, b):
            self.row({ts: 1, bs: -1}, hi=0)
        self.eq({x: 1, **{bs: -nodes[s] for s, bs in enumerate(b)},
                 **{ts: -(nodes[s+1]-nodes[s]) for s, ts in enumerate(t)}})
        self.eq({y: 1, **{bs: -vals[s] for s, bs in enumerate(b)},
                 **{ts: -(vals[s+1]-vals[s]) for s, ts in enumerate(t)}})
        return y

    def clip(self, name, q, d, qlo, qhi, dlo, dhi):
        """c=clip(d,0,q) with three exhaustive, exact disjuncts."""
        c = self.var('clipped_' + name, 0, qhi)
        self.row({c: 1, q: -1}, hi=0)
        low, mid, high = [self.var(f'{name}_clip_{s}', binary=True)
                          for s in ('low', 'middle', 'high')]
        self.eq({low: 1, mid: 1, high: 1}, 1)
        # low: d<=0, c=0
        m = max(0, dhi)
        self.row({d: 1, low: m}, hi=m)
        self.row({c: 1, low: qhi}, hi=qhi)
        # middle: 0<=d<=q, c=d
        m = max(0, -dlo)
        self.row({d: 1, mid: -m}, lo=-m)
        m = max(0, dhi-qlo)
        self.row({d: 1, q: -1, mid: m}, hi=m)
        m = max(0, qhi-dlo)
        self.row({c: 1, d: -1, mid: m}, hi=m)
        m = max(0, dhi)
        self.row({d: 1, c: -1, mid: m}, hi=m)
        # high: d>=q, c=q
        m = max(0, qhi-dlo)
        self.row({d: 1, q: -1, high: -m}, lo=-m)
        self.row({q: 1, c: -1, high: qhi}, hi=qhi)
        return c

    def solve(self):
        mat = coo_matrix((self.data, (self.rows, self.cols)),
                         shape=(len(self.row_lb), len(self.names))).tocsr()
        return milp(np.array(self.obj), integrality=np.array(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(mat, self.row_lb, self.row_ub),
                    options={'mip_rel_gap': 1e-9})


def build(epsilon):
    s = SPEC; m = Model(); names = s['wells']
    domains = s['decision_variables']['domains']; fixed = s['decision_variables']['fixed']
    q = {w: m.var('q_' + w, *(domains[w] if w in domains else (fixed[w], fixed[w]))) for w in names}
    m.row({v: 1 for v in q.values()}, hi=s['decision_variables']['capacity_requested'])
    Q = m.var('Q', s['pwl_functions']['Q2']['nodes'][0], s['pwl_functions']['Q2']['nodes'][-1])
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var('own_INJECT3', (domains['INJECT3'][0]-80)/20, (domains['INJECT3'][1]-80)/20)
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    own2 = m.pwl('own2_INJECT3', own3, s['pwl_functions']['own2_INJECT3'])
    Q2 = m.pwl('Q2', Q, s['pwl_functions']['Q2'])
    r, d = {}, {}
    for w in names:
        cf = s['layer1_deficit_models'][w]
        if not cf:
            r[w] = q[w]
            continue
        qlo, qhi = domains[w] if w in domains else (fixed[w], fixed[w])
        dlo, dhi = s['deficit_bounds'][w]
        # Published deficit bounds only calibrate Big-M in clip(); they are
        # deliberately not variable bounds or feasibility constraints.
        d[w] = m.var('deficit_' + w)
        terms = {d[w]: 1, Q: -cf.get('Q', 0), Q2: -cf.get('Q2', 0), own2: -cf.get('own2', 0)}
        if 'own' in cf:
            terms[q[w]] = -cf['own']/20
        rhs = cf.get('intercept', 0) - cf.get('own', 0)*4
        m.eq(terms, rhs)
        c = m.clip(w, q[w], d[w], qlo, qhi, dlo, dhi)
        r[w] = m.var('r_' + w, 0, qhi)
        m.eq({r[w]: 1, q[w]: -1, c: 1})
    Z = m.var('Z', s['pwl_functions']['Z2']['nodes'][0], s['pwl_functions']['Z2']['nodes'][-1])
    m.eq({Z: 20, **{v: -1 for v in r.values()}}, -600)
    Z2 = m.pwl('Z2', Z, s['pwl_functions']['Z2'])
    fc = s['layer2']['FOPT']['coefficients']
    FOPT = m.var('FOPT')
    fterms = {FOPT: 1, Z2: -fc['Z2']}
    for i, w in enumerate(names, 1):
        fterms[r[w]] = -fc[f'r{i}']/20
    m.eq(fterms, fc['intercept'] - 4*sum(fc[f'r{i}'] for i in range(1, 9)))
    wc = s['layer2']['FWIT']['coefficients']
    FWIT = m.var('FWIT')
    m.eq({FWIT: 1, Z: -wc['Z']}, wc['intercept'])
    m.row({FWIT: 1}, hi=epsilon)
    ext = s['experimental_extension']; regime = {}
    for w in ext['wells']:
        y = m.var('regime_' + w, binary=True); regime[w] = y
        qlo, qhi = domains[w]; threshold = ext['regime_threshold']
        # y=0 => q<=threshold; y=1 => q>=threshold
        m.row({q[w]: 1, y: -(qhi-threshold)}, hi=threshold)
        m.row({q[w]: 1, y: -(threshold-qlo)}, lo=qlo)
    m.row({q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])
    m.row({y: 1 for y in regime.values()}, hi=ext['max_high_regimes'])
    m.obj[FOPT] = -1
    return m, q, r, regime, FOPT, FWIT


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--epsilon', type=float, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error('epsilon must be finite')
    m, q, r, regimes, fopt, fwit = build(args.epsilon)
    result = m.solve()
    status = {0: 'optimal', 1: 'limit', 2: 'infeasible', 3: 'unbounded', 4: 'solver_error'}.get(result.status, 'solver_error')
    out = {'status': status, 'epsilon_FWIT': args.epsilon,
           'requested': None, 'realized': None, 'R': None, 'FOPT': None,
           'FWIT': None, 'solver_gap': None, 'regimes': None}
    if result.x is not None:
        x = result.x
        out.update(requested={w: float(x[j]) for w, j in q.items()},
                   realized={w: float(x[j]) for w, j in r.items()},
                   R=float(sum(x[j] for j in r.values())),
                   FOPT=float(x[fopt]), FWIT=float(x[fwit]),
                   solver_gap=float(result.mip_gap) if result.mip_gap is not None else None,
                   regimes={w: int(round(x[j])) for w, j in regimes.items()})
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False) + '\n')
    if status != 'optimal':
        raise SystemExit(2)


if __name__ == '__main__':
    main()
