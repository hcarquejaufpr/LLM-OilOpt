#!/usr/bin/env python3
"""Exact public P2 MILP, with disjunctive PWL graphs and clipping."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.lhs, self.rhs, self.labels = [], [], [], []
        self.objective = {}

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, label, terms, lo=-math.inf, hi=math.inf):
        self.labels.append(label)
        self.rows.append({i: c for i, c in terms.items() if c})
        self.lhs.append(lo)
        self.rhs.append(hi)

    def eq(self, label, terms, value=0):
        self.row(label, terms, value, value)

    def pwl(self, name, x, table):
        xs, ys = table['nodes'], table['values']
        n = len(xs)
        lam = [self.var(f'{name}.lambda.{j}', 0, 1) for j in range(n)]
        seg = [self.var(f'{name}.segment.{j}', binary=True) for j in range(n-1)]
        value = self.var(f'{name}.value', min(ys), max(ys))
        self.eq(f'{name}.lambda_sum', {i: 1 for i in lam}, 1)
        self.eq(f'{name}.segment_sum', {i: 1 for i in seg}, 1)
        self.eq(f'{name}.argument', {x: 1, **{i: -v for i, v in zip(lam, xs)}})
        self.eq(f'{name}.value_eq', {value: 1, **{i: -v for i, v in zip(lam, ys)}})
        for j, i in enumerate(lam):
            terms = {i: 1}
            if j > 0:
                terms[seg[j-1]] = -1
            if j < n-1:
                terms[seg[j]] = -1
            self.row(f'{name}.adjacency.{j}', terms, hi=0)
        return value

    def positive_part(self, name, d, lower, upper):
        if lower == upper == 0:
            return None
        b = self.var(f'{name}.positive', binary=True)
        p = self.var(f'{name}.clipped_deficit', 0, max(0, upper))
        self.row(f'{name}.positive_ge_deficit', {p: 1, d: -1}, lo=0)
        self.row(f'{name}.positive_le_active', {p: 1, b: -upper}, hi=0)
        # p <= d - lower*(1-b): p-d-lower*b <= -lower
        self.row(f'{name}.positive_le_deficit', {p: 1, d: -1, b: -lower}, hi=-lower)
        return p

    def matrices(self):
        rr, cc, vv = [], [], []
        for k, row in enumerate(self.rows):
            for j, val in row.items():
                rr.append(k); cc.append(j); vv.append(val)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for i, val in self.objective.items():
            c[i] = val
        return c, a


def build(public, epsilon):
    m = Model()
    wells = public['wells']
    dv = public['decision_variables']
    q = {}
    for w in wells:
        if w in dv['fixed']:
            q[w] = m.var(f'q.{w}', dv['fixed'][w], dv['fixed'][w])
        else:
            q[w] = m.var(f'q.{w}', *dv['domains'][w])
    m.row('requested_capacity', {q[w]: 1 for w in wells}, hi=dv['capacity_requested'])
    Q = m.var('Q', public['pwl_functions']['Q2']['nodes'][0], public['pwl_functions']['Q2']['nodes'][-1])
    m.eq('Q_definition', {Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var('own.INJECT3', *[ (v-80)/20 for v in dv['domains']['INJECT3'] ])
    m.eq('own3_definition', {own3: 20, q['INJECT3']: -1}, -80)
    own2 = m.pwl('own2_INJECT3', own3, public['pwl_functions']['own2_INJECT3'])
    Q2 = m.pwl('Q2', Q, public['pwl_functions']['Q2'])
    r = {}
    for w in wells:
        terms = public['layer1_deficit_models'][w]
        lo, hi = public['deficit_bounds'][w]
        if not terms:
            r[w] = m.var(f'r.{w}', 0, dv['fixed'].get(w, dv['domains'].get(w, [0, 0])[1]))
            m.eq(f'{w}.realized_equals_requested', {r[w]: 1, q[w]: -1})
            continue
        d = m.var(f'deficit.{w}')
        expr = {d: 1, Q: -terms.get('Q', 0)}
        owncoef = terms.get('own', 0)
        if owncoef:
            expr[q[w]] = expr.get(q[w], 0) - owncoef / 20
        if 'own2' in terms:
            expr[own2] = -terms['own2']
        if 'Q2' in terms:
            expr[Q2] = -terms['Q2']
        m.eq(f'{w}.deficit_definition', expr, terms.get('intercept', 0) - owncoef * 4)
        p = m.positive_part(w, d, lo, hi)
        r[w] = m.var(f'r.{w}', 0, dv['fixed'].get(w, dv['domains'].get(w, [0, 0])[1]))
        m.eq(f'{w}.realized_definition', {r[w]: 1, q[w]: -1, p: 1})
    R = m.var('R')
    m.eq('R_definition', {R: 1, **{r[w]: -1 for w in wells}})
    Z = m.var('Z', public['pwl_functions']['Z2']['nodes'][0], public['pwl_functions']['Z2']['nodes'][-1])
    m.eq('Z_definition', {Z: 20, R: -1}, -600)
    Z2 = m.pwl('Z2', Z, public['pwl_functions']['Z2'])
    fc = public['layer2']['FOPT']['coefficients']
    FOPT = m.var('FOPT')
    expr = {FOPT: 1, Z2: -fc['Z2']}
    for j, w in enumerate(wells, 1):
        expr[r[w]] = -fc[f'r{j}']/20
    m.eq('FOPT_definition', expr, fc['intercept'] - sum(fc[f'r{j}']*4 for j in range(1, 9)))
    fw = public['layer2']['FWIT']['coefficients']
    FWIT = m.var('FWIT')
    m.eq('FWIT_definition', {FWIT: 1, Z: -fw['Z']}, fw['intercept'])
    m.row('epsilon_FWIT', {FWIT: 1}, hi=epsilon)
    m.objective[FOPT] = -1
    regimes = {}
    if 'experimental_extension' in public:
        ext = public['experimental_extension']
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            y = m.var(f'regime.{w}', binary=True)
            regimes[w] = y
            lower, upper = dv['domains'][w]
            # q <= threshold + (upper-threshold)*y
            m.row(f'{w}.low_regime', {q[w]: 1, y: -(upper-threshold)}, hi=threshold)
            # q >= lower + (threshold-lower)*y
            m.row(f'{w}.high_regime', {q[w]: 1, y: -(threshold-lower)}, lo=lower)
        m.row('regime_cardinality', {i: 1 for i in regimes.values()}, hi=ext['max_high_regimes'])
        m.row('experimental_group_capacity', {q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])
    return m, {'q': q, 'r': r, 'R': R, 'FOPT': FOPT, 'FWIT': FWIT, 'regimes': regimes}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    public = json.loads(PUBLIC.read_text())
    model, ids = build(public, args.epsilon)
    c, a = model.matrices()
    result = milp(c, integrality=np.array(model.integer), bounds=Bounds(model.lower, model.upper),
                  constraints=LinearConstraint(a, model.lhs, model.rhs),
                  options={'mip_rel_gap': 1e-9, 'time_limit': 100})
    if result.x is None:
        payload = {'status': 'infeasible' if result.status == 2 else 'error',
                   'epsilon_FWIT': args.epsilon, 'requested': {}, 'realized': {},
                   'R': None, 'FOPT': None, 'FWIT': None, 'solver_gap': None}
        if ids['regimes']:
            payload['regimes'] = {}
    else:
        x = result.x
        payload = {'status': 'optimal' if result.status == 0 else 'limit',
                   'epsilon_FWIT': args.epsilon,
                   'requested': {w: float(x[i]) for w, i in ids['q'].items()},
                   'realized': {w: float(x[i]) for w, i in ids['r'].items()},
                   'R': float(x[ids['R']]), 'FOPT': float(x[ids['FOPT']]),
                   'FWIT': float(x[ids['FWIT']]),
                   'solver_gap': float(result.mip_gap) if result.mip_gap is not None else None}
        if ids['regimes']:
            payload['regimes'] = {w: int(round(x[i])) for w, i in ids['regimes'].items()}
    args.output.write_text(json.dumps(payload, indent=2) + '\n')
    if result.x is None:
        raise SystemExit(2)


if __name__ == '__main__':
    main()
