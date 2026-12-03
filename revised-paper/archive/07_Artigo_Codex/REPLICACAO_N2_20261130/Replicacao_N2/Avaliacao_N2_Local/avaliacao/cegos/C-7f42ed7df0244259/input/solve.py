#!/usr/bin/env python3
"""Exact mixed-integer linear representation of the public P2 problem."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

ROOT = Path(__file__).resolve().parent


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer, self.rows = [], [], [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return k

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append((terms, lo, hi))

    def eq(self, terms, value=0):
        self.row(terms, value, value)

    def pwl(self, label, x, definition):
        xs, ys = definition['nodes'], definition['values']
        y = self.var(label)
        segments = [self.var(f'{label}_segment_{j}', binary=True) for j in range(len(xs)-1)]
        fractions = [self.var(f'{label}_fraction_{j}', lo=0, hi=1) for j in range(len(xs)-1)]
        self.eq({k: 1 for k in segments}, 1)
        for a, b in zip(fractions, segments):
            self.row({a: 1, b: -1}, hi=0)
        rx, ry = {x: 1}, {y: 1}
        for j, (s, f) in enumerate(zip(segments, fractions)):
            rx[s] = -xs[j]
            rx[f] = -(xs[j+1]-xs[j])
            ry[s] = -ys[j]
            ry[f] = -(ys[j+1]-ys[j])
        self.eq(rx)
        self.eq(ry)
        return y

    def solve(self, objective):
        mat = lil_matrix((len(self.rows), len(self.names)))
        lb, ub = [], []
        for j, (terms, lo, hi) in enumerate(self.rows):
            for k, v in terms.items():
                mat[j, k] = v
            lb.append(lo)
            ub.append(hi)
        c = np.zeros(len(self.names))
        for k, v in objective.items():
            c[k] = v
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(mat.tocsr(), lb, ub),
                    options={'mip_rel_gap': 1e-9})


def build_and_solve(p, epsilon):
    m = Model()
    wells = p['wells']
    fixed = p['decision_variables']['fixed']
    domains = p['decision_variables']['domains']
    q = {w: m.var('q_'+w, *( (fixed[w], fixed[w]) if w in fixed else domains[w])) for w in wells}
    m.row({v: 1 for v in q.values()}, hi=p['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var('own_INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    own2 = m.pwl('own2_INJECT3', own3, p['pwl_functions']['own2_INJECT3'])
    Q2 = m.pwl('Q2', Q, p['pwl_functions']['Q2'])

    r = {}
    for w in wells:
        d = m.var('deficit_'+w)
        co = p['layer1_deficit_models'][w]
        terms = {d: 1, Q: -co.get('Q', 0), q[w]: -co.get('own', 0)/20}
        if w == 'INJECT3':
            terms[own2] = -co['own2']
            terms[Q2] = -co['Q2']
        m.eq(terms, co.get('intercept', 0)-4*co.get('own', 0))
        # All supplied deficit upper bounds are below the respective minimum q.
        # Thus clip(d,0,q) equals max(d,0) over the public domain.
        L, U = p['deficit_bounds'][w]
        t = m.var('clipped_deficit_'+w)
        if L == U == 0:
            m.eq({t: 1}, 0)
        else:
            b = m.var('positive_deficit_'+w, binary=True)
            m.row({t: 1, d: -1}, lo=0)
            m.row({t: 1}, lo=0)
            m.row({t: 1, b: -U}, hi=0)
            m.row({t: 1, d: -1, b: -L}, hi=-L)
        r[w] = m.var('r_'+w)
        m.eq({r[w]: 1, q[w]: -1, t: 1})

    R = m.var('R')
    m.eq({R: 1, **{v: -1 for v in r.values()}})
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl('Z2', Z, p['pwl_functions']['Z2'])
    fw = p['layer2']['FWIT']['coefficients']
    m.row({Z: fw['Z']}, hi=epsilon-fw['intercept'])

    regimes = {}
    if 'experimental_extension' in p:
        ex = p['experimental_extension']
        threshold = ex['regime_threshold']
        for w in ex['wells']:
            y = regimes[w] = m.var('regime_'+w, binary=True)
            lo, hi = domains[w]
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({y: 1 for y in regimes.values()}, hi=ex['max_high_regimes'])
        m.row({q[w]: 1 for w in ex['wells']}, hi=ex['group_capacity'])

    fc = p['layer2']['FOPT']['coefficients']
    objective = {r[w]: -fc[f'r{i}']/20 for i, w in enumerate(wells, 1)}
    objective[Z2] = -fc['Z2']
    sol = m.solve(objective)
    if sol.x is None or sol.status != 0:
        raise RuntimeError(f'MILP did not certify an optimum: status={sol.status}; {sol.message}')
    v = sol.x
    requested = {w: float(v[q[w]]) for w in wells}
    realized = {w: float(v[r[w]]) for w in wells}
    fopt = fc['intercept'] + sum(fc[f'r{i}']*(realized[w]-80)/20 for i,w in enumerate(wells,1)) + fc['Z2']*v[Z2]
    fwit = fw['intercept']+fw['Z']*v[Z]
    out = {'status': 'optimal', 'epsilon_FWIT': epsilon, 'requested': requested,
           'realized': realized, 'R': float(v[R]), 'FOPT': float(fopt),
           'FWIT': float(fwit), 'solver_gap': float(sol.mip_gap)}
    if regimes:
        out['regimes'] = {w: int(round(v[y])) for w,y in regimes.items()}
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    p = json.loads((ROOT/'shared/problema_p2_public.json').read_text())
    result = build_and_solve(p, args.epsilon)
    args.output.write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__':
    main()
