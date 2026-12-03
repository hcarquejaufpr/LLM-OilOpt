#!/usr/bin/env python3
"""Exact MILP for the public P2 instance. Requires SciPy/HiGHS."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

ROOT = Path(__file__).resolve().parent


class LinearModel:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.row_lo, self.row_hi = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def add(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({i: v for i, v in terms.items() if v != 0})
        self.row_lo.append(lo)
        self.row_hi.append(hi)

    def eq(self, terms, value=0):
        self.add(terms, value, value)

    def pwl(self, name, x, spec):
        xs, ys = spec['nodes'], spec['values']
        if len(xs) != len(ys) or len(xs) < 2 or any(a >= b for a, b in zip(xs, xs[1:])):
            raise ValueError(f'invalid PWL nodes for {name}')
        out = self.var(name, min(ys), max(ys))
        segments = [self.var(f'{name}_segment_{j}', binary=True) for j in range(len(xs)-1)]
        t = [self.var(f'{name}_fraction_{j}', 0, 1) for j in range(len(xs)-1)]
        self.eq({j: 1 for j in segments}, 1)
        for tj, bj in zip(t, segments):
            self.add({tj: 1, bj: -1}, hi=0)
        xrow = {x: 1}
        yrow = {out: 1}
        for j, (bj, tj) in enumerate(zip(segments, t)):
            xrow[bj] = -xs[j]
            xrow[tj] = -(xs[j+1]-xs[j])
            yrow[bj] = -ys[j]
            yrow[tj] = -(ys[j+1]-ys[j])
        self.eq(xrow)
        self.eq(yrow)
        return out

    def matrices(self):
        rr, cc, vv = [], [], []
        for j, row in enumerate(self.rows):
            for i, value in row.items():
                rr.append(j); cc.append(i); vv.append(value)
        matrix = coo_array((np.array(vv), (np.array(rr, dtype=np.int32), np.array(cc, dtype=np.int32))),
                           shape=(len(self.rows), len(self.names))).tocsr()
        return Bounds(self.lower, self.upper), LinearConstraint(matrix, self.row_lo, self.row_hi)


def build(public, epsilon):
    m = LinearModel()
    wells = public['wells']
    decision = public['decision_variables']
    q = {}
    for w in wells:
        if w in decision['fixed']:
            v = decision['fixed'][w]
            q[w] = m.var('q_'+w, v, v)
        else:
            lo, hi = decision['domains'][w]
            q[w] = m.var('q_'+w, lo, hi)
    m.add({q[w]: 1 for w in wells}, hi=decision['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own = {}
    for w in wells:
        own[w] = m.var('own_'+w)
        m.eq({own[w]: 20, q[w]: -1}, -80)
    pwl = public['pwl_functions']
    own2 = m.pwl('own2_INJECT3', own['INJECT3'], pwl['own2_INJECT3'])
    Q2 = m.pwl('Q2', Q, pwl['Q2'])
    r = {}
    for w in wells:
        coeff = public['layer1_deficit_models'][w]
        d = m.var('deficit_'+w)
        row = {d: 1}
        for key, idx in [('own', own[w]), ('Q', Q), ('own2', own2), ('Q2', Q2)]:
            if key in coeff:
                row[idx] = row.get(idx, 0) - coeff[key]
        m.eq(row, coeff.get('intercept', 0))
        # The published valid deficit upper bound is smaller than every q lower bound.
        # Thus clip(d,0,q)=max(d,0) throughout the public domain.
        lo, hi = public['deficit_bounds'][w]
        qlo = decision['fixed'].get(w, decision['domains'].get(w, [None])[0])
        if hi >= qlo:
            raise ValueError(f'clipping simplification not certified for {w}')
        h = m.var('positive_deficit_'+w, 0)
        if lo >= 0:
            m.eq({h: 1, d: -1})
        elif hi <= 0:
            m.eq({h: 1})
        else:
            active = m.var('positive_deficit_active_'+w, binary=True)
            # h>=d; h<=d-lo*(1-active); h<=hi*active; h>=0 by domain.
            m.add({h: 1, d: -1}, lo=0)
            m.add({h: 1, d: -1, active: -lo}, hi=-lo)
            m.add({h: 1, active: -hi}, hi=0)
        r[w] = m.var('r_'+w)
        m.eq({r[w]: 1, q[w]: -1, h: 1})
    R = m.var('R')
    m.eq({R: 1, **{r[w]: -1 for w in wells}})
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl('Z2', Z, pwl['Z2'])
    fc = public['layer2']['FOPT']['coefficients']
    FOPT = m.var('FOPT')
    frow = {FOPT: 1, Z2: -fc['Z2']}
    for i, w in enumerate(wells, 1):
        frow[r[w]] = -fc[f'r{i}']/20
    m.eq(frow, fc['intercept'] - sum(fc[f'r{i}']*80/20 for i in range(1, len(wells)+1)))
    fw = public['layer2']['FWIT']['coefficients']
    FWIT = m.var('FWIT')
    m.eq({FWIT: 1, Z: -fw['Z']}, fw['intercept'])
    m.add({FWIT: 1}, hi=epsilon)
    regimes = {}
    if 'experimental_extension' in public:
        ext = public['experimental_extension']
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            y = regimes[w] = m.var('regime_'+w, binary=True)
            qlo, qhi = decision['domains'][w]
            # q <= threshold when y=0; q >= threshold when y=1.
            m.add({q[w]: 1, y: -(qhi-threshold)}, hi=threshold)
            m.add({q[w]: 1, y: -(threshold-qlo)}, lo=qlo)
        m.add({regimes[w]: 1 for w in ext['wells']}, hi=ext['max_high_regimes'])
        m.add({q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])
    return m, {'q': q, 'r': r, 'R': R, 'FOPT': FOPT, 'FWIT': FWIT, 'regimes': regimes}


def solve(epsilon):
    public = json.loads((ROOT/'shared/problema_p2_public.json').read_text())
    m, v = build(public, epsilon)
    bounds, constraints = m.matrices()
    objective = np.zeros(len(m.names))
    objective[v['FOPT']] = -1
    result = milp(objective, integrality=np.array(m.integer, dtype=np.int32),
                  bounds=bounds, constraints=constraints,
                  options={'mip_rel_gap': 1e-9, 'time_limit': 110})
    output = {'status': 'optimal' if result.status == 0 else ('feasible' if result.x is not None else 'infeasible_or_error'),
              'epsilon_FWIT': epsilon, 'requested': None, 'realized': None,
              'R': None, 'FOPT': None, 'FWIT': None, 'solver_gap': None}
    if result.x is not None:
        x = result.x
        output.update(requested={w: float(x[i]) for w, i in v['q'].items()},
                      realized={w: float(x[i]) for w, i in v['r'].items()},
                      R=float(x[v['R']]), FOPT=float(x[v['FOPT']]),
                      FWIT=float(x[v['FWIT']]), solver_gap=float(result.mip_gap))
        if v['regimes']:
            output['regimes'] = {w: int(round(x[i])) for w, i in v['regimes'].items()}
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    result = solve(args.epsilon)
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    if result['status'] not in ('optimal', 'feasible'):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
