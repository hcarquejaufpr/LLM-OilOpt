#!/usr/bin/env python3
"""Exact MILP graph formulation of the public P2 model (SciPy/HiGHS)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / 'shared/problema_p2_public.json').read_text())


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.lower, self.upper = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lo)
        self.ub.append(1 if binary else hi)
        self.integrality.append(int(binary))
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append(terms)
        self.lower.append(lo)
        self.upper.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def le(self, terms, rhs):
        self.row(terms, hi=rhs)

    def ge(self, terms, rhs):
        self.row(terms, lo=rhs)

    def pwl(self, name, x, spec):
        """Disaggregated segment graph: exactly one segment, local fraction in [0,1]."""
        xs, ys = spec['nodes'], spec['values']
        assert len(xs) == len(ys) and all(a < b for a, b in zip(xs, xs[1:]))
        y = self.var(name)
        seg = [self.var(f'{name}_segment_{j}', binary=True) for j in range(len(xs)-1)]
        frac = [self.var(f'{name}_fraction_{j}', lo=0) for j in range(len(seg))]
        self.eq({j: 1 for j in seg}, 1)
        for a, b in zip(frac, seg):
            self.le({a: 1, b: -1}, 0)
        rx, ry = {x: 1}, {y: 1}
        for j, (a, b) in enumerate(zip(frac, seg)):
            rx[b] = rx.get(b, 0) - xs[j]
            rx[a] = rx.get(a, 0) - (xs[j+1]-xs[j])
            ry[b] = ry.get(b, 0) - ys[j]
            ry[a] = ry.get(a, 0) - (ys[j+1]-ys[j])
        self.eq(rx, 0)
        self.eq(ry, 0)
        return y

    def clip(self, name, d, q):
        # M=1000 exceeds every possible |deficit| and requested rate, as
        # certified by interval arithmetic over the public domains in model.json.
        M = 1000.0
        c = self.var(f'{name}_positive_deficit', lo=0)
        positive = self.var(f'{name}_deficit_positive', binary=True)
        self.ge({c: 1, d: -1}, 0)
        self.le({c: 1, d: -1, positive: M}, M)
        self.le({c: 1, positive: -M}, 0)
        t = self.var(f'{name}_clipped_deficit', lo=0)
        below = self.var(f'{name}_below_requested', binary=True)
        self.le({t: 1, c: -1}, 0)
        self.le({t: 1, q: -1}, 0)
        self.ge({t: 1, c: -1, below: -M}, -M)
        self.ge({t: 1, q: -1, below: M}, 0)
        return t

    def solve(self, fopt):
        a = lil_matrix((len(self.rows), len(self.names)))
        for k, row in enumerate(self.rows):
            for j, v in row.items():
                a[k, j] = v
        obj = np.zeros(len(self.names))
        obj[fopt] = -1
        result = milp(obj, integrality=np.array(self.integrality),
                      bounds=Bounds(self.lb, self.ub),
                      constraints=LinearConstraint(a.tocsr(), self.lower, self.upper),
                      options={'mip_rel_gap': 1e-9})
        return result


def build(epsilon):
    p = DATA
    m = Model()
    wells = p['wells']
    dv = p['decision_variables']
    q = {}
    for w in wells:
        lo, hi = ([dv['fixed'][w]]*2 if w in dv['fixed'] else dv['domains'][w])
        q[w] = m.var('q_' + w, lo, hi)
    m.le({q[w]: 1 for w in wells}, dv['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var('own_INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    f = p['pwl_functions']
    own2 = m.pwl('own2_INJECT3', own3, f['own2_INJECT3'])
    Q2 = m.pwl('Q2', Q, f['Q2'])
    r = {}
    for w in wells:
        co = p['layer1_deficit_models'][w]
        d = m.var('deficit_' + w)
        terms = {d: 1}
        if 'Q' in co:
            terms[Q] = -co['Q']
        if 'own' in co:
            terms[q[w]] = -co['own']/20
        if w == 'INJECT3':
            terms[own2] = -co['own2']
            terms[Q2] = -co['Q2']
        m.eq(terms, co.get('intercept', 0) - co.get('own', 0)*4)
        t = m.clip(w, d, q[w])
        r[w] = m.var('r_' + w, lo=0)
        m.eq({r[w]: 1, q[w]: -1, t: 1}, 0)
    R = m.var('R')
    m.eq({R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl('Z2', Z, f['Z2'])
    fc = p['layer2']['FOPT']['coefficients']
    FOPT = m.var('FOPT')
    terms = {FOPT: 1, Z2: -fc['Z2']}
    for i, w in enumerate(wells, 1):
        terms[r[w]] = -fc[f'r{i}']/20
    m.eq(terms, fc['intercept'] - sum(fc[f'r{i}']*4 for i in range(1, 9)))
    wc = p['layer2']['FWIT']['coefficients']
    FWIT = m.var('FWIT')
    m.eq({FWIT: 1, Z: -wc['Z']}, wc['intercept'])
    m.le({FWIT: 1}, epsilon)
    regimes = {}
    if 'experimental_extension' in p:
        ext = p['experimental_extension']
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            y = m.var('regime_' + w, binary=True)
            regimes[w] = y
            lo, hi = dv['domains'][w]
            # y=0 => q<=threshold; y=1 => q>=threshold.
            m.le({q[w]: 1, y: -(hi-threshold)}, threshold)
            m.ge({q[w]: 1, y: -(threshold-lo)}, lo)
        m.le({v: 1 for v in regimes.values()}, ext['max_high_regimes'])
        m.le({q[w]: 1 for w in ext['wells']}, ext['group_capacity'])
    return m, q, r, R, FOPT, FWIT, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    m, q, r, R, FOPT, FWIT, regimes = build(args.epsilon)
    res = m.solve(FOPT)
    if res.x is None or res.status != 0:
        payload = {'status': 'infeasible' if res.status == 2 else 'error',
                   'epsilon_FWIT': args.epsilon, 'requested': None,
                   'realized': None, 'R': None, 'FOPT': None,
                   'FWIT': None, 'solver_gap': None,
                   'solver_message': str(res.message)}
        if regimes:
            payload['regimes'] = None
        args.output.write_text(json.dumps(payload, indent=2) + '\n')
        return 2
    x = res.x
    payload = {'status': 'optimal', 'epsilon_FWIT': args.epsilon,
               'requested': {w: float(x[j]) for w, j in q.items()},
               'realized': {w: float(x[j]) for w, j in r.items()},
               'R': float(x[R]), 'FOPT': float(x[FOPT]), 'FWIT': float(x[FWIT]),
               'solver_gap': float(res.mip_gap)}
    if regimes:
        payload['regimes'] = {w: int(round(x[j])) for w, j in regimes.items()}
    args.output.write_text(json.dumps(payload, indent=2) + '\n')
    print(json.dumps({'status': payload['status'], 'FOPT': payload['FOPT'],
                      'solver_gap': payload['solver_gap']}))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
