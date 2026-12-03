#!/usr/bin/env python3
"""Exact mixed-integer linear representation of the public P2 model."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer, self.objective = [], [], [], [], []
        self.rows, self.cols, self.data, self.row_lb, self.row_ub = [], [], [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        self.objective.append(0.0)
        return k

    def row(self, terms, lo=-math.inf, hi=math.inf):
        j = len(self.row_lb)
        for k, v in terms.items():
            if v:
                self.rows.append(j)
                self.cols.append(k)
                self.data.append(v)
        self.row_lb.append(lo)
        self.row_ub.append(hi)

    def equal(self, terms, value):
        self.row(terms, value, value)

    def pwl(self, key, x, spec):
        xs, ys = spec['nodes'], spec['values']
        value = self.var(key)
        b = [self.var(f'{key}_segment_{j}', binary=True) for j in range(len(xs)-1)]
        t = [self.var(f'{key}_fraction_{j}', 0, 1) for j in range(len(b))]
        self.equal({v: 1 for v in b}, 1)
        for bj, tj in zip(b, t):
            self.row({tj: 1, bj: -1}, hi=0)
        self.equal({x: 1, **{bj: -xs[j] for j, bj in enumerate(b)},
                    **{tj: -(xs[j+1]-xs[j]) for j, tj in enumerate(t)}}, 0)
        self.equal({value: 1, **{bj: -ys[j] for j, bj in enumerate(b)},
                    **{tj: -(ys[j+1]-ys[j]) for j, tj in enumerate(t)}}, 0)
        return value

    def solve(self):
        a = coo_matrix((self.data, (self.rows, self.cols)),
                       shape=(len(self.row_lb), len(self.names))).tocsr()
        return milp(np.array(self.objective), integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(a, self.row_lb, self.row_ub),
                    options={'mip_rel_gap': 1e-9})


def build(p, epsilon):
    m = Model()
    wells = p['wells']
    fixed, domains = p['decision_variables']['fixed'], p['decision_variables']['domains']
    q = {w: m.var('q_'+w, *(fixed[w], fixed[w]) if w in fixed else domains[w]) for w in wells}
    r = {w: m.var('r_'+w, 0, fixed[w] if w in fixed else domains[w][1]) for w in wells}
    m.row({q[w]: 1 for w in wells}, hi=p['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.equal({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var('own_INJECT3')
    m.equal({own3: 20, q['INJECT3']: -1}, -80)
    pwl_own3 = m.pwl('own2_INJECT3', own3, p['pwl_functions']['own2_INJECT3'])
    pwl_Q2 = m.pwl('Q2', Q, p['pwl_functions']['Q2'])
    for w in wells:
        c = p['layer1_deficit_models'][w]
        d = m.var('deficit_'+w)
        terms = {d: 1}
        if 'own' in c:
            terms[q[w]] = terms.get(q[w], 0) - c['own']/20
        if 'Q' in c:
            terms[Q] = -c['Q']
        if 'own2' in c:
            terms[pwl_own3] = -c['own2']
        if 'Q2' in c:
            terms[pwl_Q2] = -c['Q2']
        m.equal(terms, c.get('intercept', 0) - c.get('own', 0)*4)
        dl, du = p['deficit_bounds'][w]
        if dl == du == 0:
            m.equal({r[w]: 1, q[w]: -1}, 0)
            continue
        qmin = fixed[w] if w in fixed else domains[w][0]
        if du >= qmin:
            raise ValueError(f'Upper deficit bound does not certify two-branch clip for {w}')
        # The supplied bounds only derive safe Big-M values; they are not imposed.
        margin = 1e-7
        dl, du = min(dl, 0)-margin, max(du, 0)+margin
        active = m.var('positive_deficit_'+w, binary=True)
        m.row({d: 1, active: -du}, hi=0)
        m.row({d: 1, active: dl}, lo=dl)
        m.row({r[w]: 1, q[w]: -1, active: du}, lo=0)
        m.row({r[w]: 1, q[w]: -1}, hi=0)
        # r-q+d=0 if active=1; r-q=0 if active=0.
        m.row({r[w]: 1, q[w]: -1, d: 1, active: dl}, lo=dl)
        m.row({r[w]: 1, q[w]: -1, d: 1}, hi=0)
    R = m.var('R')
    m.equal({R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = m.var('Z')
    m.equal({Z: 20, R: -1}, -600)
    pwl_Z2 = m.pwl('Z2', Z, p['pwl_functions']['Z2'])
    fc = p['layer2']['FOPT']['coefficients']
    fopt = m.var('FOPT')
    m.equal({fopt: 1, pwl_Z2: -fc['Z2'],
             **{r[w]: -fc[f'r{i}']/20 for i, w in enumerate(wells, 1)}},
            fc['intercept']-sum(fc[f'r{i}']*4 for i in range(1, 9)))
    fw = p['layer2']['FWIT']['coefficients']
    fwit = m.var('FWIT')
    m.equal({fwit: 1, Z: -fw['Z']}, fw['intercept'])
    m.row({fwit: 1}, hi=epsilon)
    regimes = {}
    if 'experimental_extension' in p:
        e = p['experimental_extension']
        threshold = e['regime_threshold']
        for w in e['wells']:
            y = m.var('regime_'+w, binary=True)
            regimes[w] = y
            lo, hi = domains[w]
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({y: 1 for y in regimes.values()}, hi=e['max_high_regimes'])
        m.row({q[w]: 1 for w in e['wells']}, hi=e['group_capacity'])
    m.objective[fopt] = -1
    return m, dict(q=q, r=r, R=R, FOPT=fopt, FWIT=fwit, regimes=regimes)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    p = json.loads(PUBLIC.read_text())
    model, v = build(p, args.epsilon)
    result = model.solve()
    if result.x is None:
        raise RuntimeError(f'MILP failed: {result.message}')
    x = result.x
    out = {'status': 'optimal' if result.status == 0 else str(result.message),
           'epsilon_FWIT': args.epsilon,
           'requested': {w: float(x[k]) for w, k in v['q'].items()},
           'realized': {w: float(x[k]) for w, k in v['r'].items()},
           'R': float(x[v['R']]), 'FOPT': float(x[v['FOPT']]),
           'FWIT': float(x[v['FWIT']]), 'solver_gap': float(result.mip_gap)}
    if v['regimes']:
        out['regimes'] = {w: int(round(x[k])) for w, k in v['regimes'].items()}
    args.output.write_text(json.dumps(out, indent=2) + '\n')


if __name__ == '__main__':
    main()
