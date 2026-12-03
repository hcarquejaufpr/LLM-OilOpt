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
SPEC = ROOT / 'shared' / 'problema_p2_public.json'


class Builder:
    def __init__(self):
        self.names = []
        self.lb = []
        self.ub = []
        self.integrality = []
        self.rows = []
        self.lhs = []
        self.rhs = []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lo)
        self.ub.append(1 if binary else hi)
        self.integrality.append(1 if binary else 0)
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({i: v for i, v in terms.items() if v})
        self.lhs.append(lo)
        self.rhs.append(hi)

    def eq(self, terms, value):
        self.row(terms, value, value)

    def pwl(self, name, x, data):
        xs, ys = data['nodes'], data['values']
        if len(xs) != len(ys) or any(b <= a for a, b in zip(xs, xs[1:])):
            raise ValueError(f'invalid PWL nodes: {name}')
        y = self.var(name)
        segments = [(self.var(f'{name}:s{j}', binary=True),
                     self.var(f'{name}:t{j}', 0, 1)) for j in range(len(xs)-1)]
        self.eq({s: 1 for s, _ in segments}, 1)
        for s, t in segments:
            self.row({t: 1, s: -1}, hi=0)
        self.eq({x: 1, **{s: -xs[j] for j, (s, _) in enumerate(segments)},
                 **{t: -(xs[j+1]-xs[j]) for j, (_, t) in enumerate(segments)}}, 0)
        self.eq({y: 1, **{s: -ys[j] for j, (s, _) in enumerate(segments)},
                 **{t: -(ys[j+1]-ys[j]) for j, (_, t) in enumerate(segments)}}, 0)
        return y

    def solve(self, objective):
        ri, ci, data = [], [], []
        for k, row in enumerate(self.rows):
            for i, v in row.items():
                ri.append(k); ci.append(i); data.append(v)
        a = coo_matrix((data, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1
        return milp(c, integrality=np.array(self.integrality),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(a, self.lhs, self.rhs),
                    options={'mip_rel_gap': 1e-9})


def build(p, epsilon):
    b = Builder()
    wells = p['wells']
    dec = p['decision_variables']
    q = {}
    for w in wells:
        if w in dec['fixed']:
            q[w] = b.var('q:'+w, dec['fixed'][w], dec['fixed'][w])
        else:
            lo, hi = dec['domains'][w]
            q[w] = b.var('q:'+w, lo, hi)
    b.row({v: 1 for v in q.values()}, hi=dec['capacity_requested'])
    Q = b.var('Q')
    b.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    pwl = p['pwl_functions']
    Q2 = b.pwl('Q2', Q, pwl['Q2'])
    own3 = b.var('own3')
    b.eq({own3: 20, q['INJECT3']: -1}, -80)
    own32 = b.pwl('own2_INJECT3', own3, pwl['own2_INJECT3'])
    r = {}
    for w in wells:
        m = p['layer1_deficit_models'][w]
        r[w] = b.var('r:'+w)
        if not m:
            b.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d = b.var('deficit:'+w)
        terms = {d: 1, q[w]: -m.get('own', 0)/20, Q: -m.get('Q', 0)}
        if w == 'INJECT3':
            terms[own32] = -m['own2']
            terms[Q2] = -m['Q2']
        b.eq(terms, m.get('intercept', 0) - 4*m.get('own', 0))
        c = b.var('clipped:'+w)
        lo, hi = p['deficit_bounds'][w]
        qlo = dec['fixed'][w] if w in dec['fixed'] else dec['domains'][w][0]
        if hi >= qlo:
            raise ValueError(f'published bound does not establish upper clipping inactivity for {w}')
        # c=max(d,0).  The published bound proves d<q over the entire domain.
        z = b.var('positive:'+w, binary=True)
        b.row({c: 1}, lo=0)
        b.row({c: 1, d: -1}, lo=0)
        b.row({c: 1, z: -max(0, hi)}, hi=0)
        b.row({c: 1, d: -1, z: max(0, -lo)}, hi=max(0, -lo))
        b.eq({r[w]: 1, q[w]: -1, c: 1}, 0)
    R = b.var('R')
    b.eq({R: 1, **{v: -1 for v in r.values()}}, 0)
    Z = b.var('Z')
    b.eq({Z: 20, R: -1}, -600)
    Z2 = b.pwl('Z2', Z, pwl['Z2'])
    fc = p['layer2']['FOPT']['coefficients']
    F = b.var('FOPT')
    b.eq({F: 1, Z2: -fc['Z2'], **{r[w]: -fc[f'r{i}']/20 for i, w in enumerate(wells, 1)}},
         fc['intercept'] - 4*sum(fc[f'r{i}'] for i in range(1, len(wells)+1)))
    wc = p['layer2']['FWIT']['coefficients']
    W = b.var('FWIT')
    b.eq({W: 1, Z: -wc['Z']}, wc['intercept'])
    b.row({W: 1}, hi=epsilon)
    regimes = {}
    if 'experimental_extension' in p:
        e = p['experimental_extension']
        for w in e['wells']:
            y = b.var('regime:'+w, binary=True)
            regimes[w] = y
            lo, hi = ((dec['fixed'][w], dec['fixed'][w]) if w in dec['fixed']
                      else dec['domains'][w])
            threshold = e['regime_threshold']
            # y=0 -> q<=threshold; y=1 -> q>=threshold.
            b.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            b.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        b.row({v: 1 for v in regimes.values()}, hi=e['max_high_regimes'])
        b.row({q[w]: 1 for w in e['wells']}, hi=e['group_capacity'])
    return b, {'q': q, 'r': r, 'R': R, 'F': F, 'W': W, 'regimes': regimes}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--epsilon', type=float, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error('epsilon must be finite')
    p = json.loads(SPEC.read_text())
    b, v = build(p, args.epsilon)
    result = b.solve(v['F'])
    if result.x is None:
        out = {'status': 'infeasible' if result.status == 2 else 'error',
               'epsilon_FWIT': args.epsilon, 'requested': None, 'realized': None,
               'R': None, 'FOPT': None, 'FWIT': None, 'solver_gap': None,
               'message': result.message}
    else:
        x = result.x
        out = {'status': 'optimal' if result.status == 0 else 'feasible',
               'epsilon_FWIT': args.epsilon,
               'requested': {w: float(x[i]) for w, i in v['q'].items()},
               'realized': {w: float(x[i]) for w, i in v['r'].items()},
               'R': float(x[v['R']]), 'FOPT': float(x[v['F']]),
               'FWIT': float(x[v['W']]),
               'solver_gap': float(result.mip_gap)}
        if v['regimes']:
            out['regimes'] = {w: int(round(x[i])) for w, i in v['regimes'].items()}
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
