#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 problem."""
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
        self.names, self.lower, self.upper, self.integer, self.cost = [], [], [], [], []
        self.rows = []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False, cost=0):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        self.cost.append(cost)
        return i

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append((terms, lo, hi))

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def solve(self):
        A = lil_matrix((len(self.rows), len(self.names)))
        for j, (terms, _, _) in enumerate(self.rows):
            for i, v in terms.items():
                A[j, i] = v
        return milp(np.array(self.cost), integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(A.tocsr(),
                                                 [r[1] for r in self.rows],
                                                 [r[2] for r in self.rows]),
                    options={"mip_rel_gap": 1e-9})


def pwl(m, name, argument, spec):
    """Graph of continuous linear interpolation, with exactly one active segment."""
    nodes, values = spec['nodes'], spec['values']
    lam = [m.var(f'{name}_lambda_{j}', 0, 1) for j in range(len(nodes))]
    segment = [m.var(f'{name}_segment_{j}', binary=True) for j in range(len(nodes)-1)]
    value = m.var(name)
    m.eq({j: 1 for j in lam}, 1)
    m.eq({j: 1 for j in segment}, 1)
    m.eq({argument: 1, **{j: -v for j, v in zip(lam, nodes)}}, 0)
    m.eq({value: 1, **{j: -v for j, v in zip(lam, values)}}, 0)
    for j, l in enumerate(lam):
        terms = {l: 1}
        if j > 0:
            terms[segment[j-1]] = -1
        if j < len(segment):
            terms[segment[j]] = -1
        m.row(terms, hi=0)
    return value


def add_clip(m, name, d, q, dlo, dhi, qlo, qhi):
    """t = min(max(d, 0), q), with auxiliary Big-M values only."""
    umax = max(0, dhi)
    u = m.var(f'{name}_positive_deficit', 0, umax)
    t = m.var(f'{name}_clipped_deficit', 0, min(umax, qhi))
    positive = m.var(f'{name}_positive_branch', binary=True)
    below_q = m.var(f'{name}_below_q_branch', binary=True)
    m.row({u: 1, d: -1}, lo=0)
    m.row({u: 1, d: -1, positive: max(0, -dlo)}, hi=max(0, -dlo))
    m.row({u: 1, positive: -umax}, hi=0)
    m.row({t: 1, u: -1}, hi=0)
    m.row({t: 1, q: -1}, hi=0)
    M = max(0, umax - qlo)
    m.row({t: 1, u: -1, below_q: -M}, lo=-M)
    m.row({t: 1, q: -1, below_q: qhi}, lo=0)
    return t


def construct(p, epsilon):
    m = Model()
    wells = p['wells']
    fixed = p['decision_variables']['fixed']
    domains = p['decision_variables']['domains']
    q = {w: m.var(f'q_{w}', *(fixed[w], fixed[w]) if w in fixed else domains[w])
         for w in wells}
    m.row({v: 1 for v in q.values()}, hi=p['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var('own_INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    own2 = pwl(m, 'own2_INJECT3', own3, p['pwl_functions']['own2_INJECT3'])
    Q2 = pwl(m, 'Q2', Q, p['pwl_functions']['Q2'])
    r = {}
    for w in wells:
        coeff = p['layer1_deficit_models'][w]
        d = m.var(f'deficit_{w}')
        terms = {d: 1, q[w]: -coeff.get('own', 0)/20, Q: -coeff.get('Q', 0)}
        if w == 'INJECT3':
            terms[own2] = -coeff['own2']
            terms[Q2] = -coeff['Q2']
        m.eq(terms, coeff.get('intercept', 0) - 4*coeff.get('own', 0))
        qlo, qhi = (fixed[w], fixed[w]) if w in fixed else domains[w]
        dlo, dhi = p['deficit_bounds'][w]
        t = add_clip(m, w, d, q[w], dlo, dhi, qlo, qhi)
        r[w] = m.var(f'r_{w}')
        m.eq({r[w]: 1, q[w]: -1, t: 1}, 0)
    R = m.var('R')
    m.eq({R: 1, **{v: -1 for v in r.values()}}, 0)
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = pwl(m, 'Z2', Z, p['pwl_functions']['Z2'])
    fc = p['layer2']['FOPT']['coefficients']
    fopt = m.var('FOPT', cost=-1)
    fterms = {fopt: 1, Z2: -fc['Z2']}
    for i, w in enumerate(wells, 1):
        fterms[r[w]] = -fc[f'r{i}']/20
    m.eq(fterms, fc['intercept'] - 4*sum(fc[f'r{i}'] for i in range(1, 9)))
    wc = p['layer2']['FWIT']['coefficients']
    fwit = m.var('FWIT')
    m.eq({fwit: 1, Z: -wc['Z']}, wc['intercept'])
    m.row({fwit: 1}, hi=epsilon)
    regimes = {}
    if 'experimental_extension' in p:
        e = p['experimental_extension']
        for w in e['wells']:
            y = m.var(f'regime_{w}', binary=True)
            regimes[w] = y
            lo, hi = domains[w]
            threshold = e['regime_threshold']
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({y: 1 for y in regimes.values()}, hi=e['max_high_regimes'])
        m.row({q[w]: 1 for w in e['wells']}, hi=e['group_capacity'])
    return m, (q, r, R, fopt, fwit, regimes)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('--epsilon must be finite')
    p = json.loads((ROOT/'shared/problema_p2_public.json').read_text())
    m, (q, r, R, fopt, fwit, regimes) = construct(p, args.epsilon)
    result = m.solve()
    if result.status != 0 or result.x is None:
        args.output.write_text(json.dumps({'status': str(result.message),
                                           'epsilon_FWIT': args.epsilon}, indent=2) + '\n')
        raise SystemExit(f'MILP failed: {result.message}')
    x = result.x
    output = {'status': 'optimal', 'epsilon_FWIT': args.epsilon,
              'requested': {w: float(x[j]) for w, j in q.items()},
              'realized': {w: float(x[j]) for w, j in r.items()},
              'R': float(x[R]), 'FOPT': float(x[fopt]), 'FWIT': float(x[fwit]),
              'solver_gap': float(result.mip_gap)}
    if regimes:
        output['regimes'] = {w: int(round(x[j])) for w, j in regimes.items()}
    args.output.write_text(json.dumps(output, indent=2) + '\n')


if __name__ == '__main__':
    main()
