#!/usr/bin/env python3
"""Exact MILP for the public P2 problem, using SciPy/HiGHS."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / 'shared' / 'problema_p2_public.json').read_text())


class Model:
    def __init__(self):
        self.variables = []
        self.rows = []
        self.objective = {}

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.variables)
        self.variables.append({'name': name, 'lower': lo, 'upper': hi, 'binary': binary})
        return i

    def row(self, name, terms, lo=-math.inf, hi=math.inf):
        coeff = {}
        for i, a in terms.items():
            coeff[i] = coeff.get(i, 0.0) + a
        self.rows.append({'name': name, 'coefficients': coeff, 'lower': lo, 'upper': hi})

    def eq(self, name, terms, rhs=0):
        self.row(name, terms, rhs, rhs)

    def pwl(self, key, argument):
        spec = DATA['pwl_functions'][key]
        xs, ys = spec['nodes'], spec['values']
        value = self.var('pwl_' + key, min(ys), max(ys))
        selectors = [self.var(f'{key}_segment_{j}', 0, 1, True) for j in range(len(xs)-1)]
        fractions = [self.var(f'{key}_fraction_{j}', 0, 1) for j in range(len(xs)-1)]
        self.eq(key + '_one_segment', {s: 1 for s in selectors}, 1)
        for j, (f, s) in enumerate(zip(fractions, selectors)):
            self.row(f'{key}_fraction_active_{j}', {f: 1, s: -1}, hi=0)
        terms = {argument: 1}
        for j, (s, f) in enumerate(zip(selectors, fractions)):
            terms[s] = -xs[j]
            terms[f] = -(xs[j+1]-xs[j])
        self.eq(key + '_argument', terms)
        terms = {value: 1}
        for j, (s, f) in enumerate(zip(selectors, fractions)):
            terms[s] = -ys[j]
            terms[f] = -(ys[j+1]-ys[j])
        self.eq(key + '_value', terms)
        return value

    def arrays(self):
        ii, jj, vv = [], [], []
        for k, row in enumerate(self.rows):
            for j, val in row['coefficients'].items():
                ii.append(k); jj.append(j); vv.append(val)
        a = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.variables))).tocsr()
        lb = np.array([r['lower'] for r in self.rows])
        ub = np.array([r['upper'] for r in self.rows])
        vlo = np.array([v['lower'] for v in self.variables])
        vhi = np.array([v['upper'] for v in self.variables])
        integer = np.array([int(v['binary']) for v in self.variables])
        c = np.zeros(len(self.variables))
        for j, val in self.objective.items():
            c[j] = -val
        return c, integer, Bounds(vlo, vhi), LinearConstraint(a, lb, ub)

    def export(self):
        def clean(x):
            if x == math.inf: return None
            if x == -math.inf: return None
            return x
        names = [v['name'] for v in self.variables]
        return {
            'schema': 'p2-exact-milp-v1',
            'source': 'shared/problema_p2_public.json',
            'parameter': {'name': 'epsilon_FWIT', 'meaning': 'upper bound on FWIT'},
            'sense': 'maximize',
            'objective': {names[i]: a for i, a in self.objective.items()},
            'variables': [{**v, 'lower': clean(v['lower']), 'upper': clean(v['upper'])} for v in self.variables],
            'constraints': [{'name': r['name'], 'coefficients': {names[i]: a for i, a in r['coefficients'].items()}, 'lower': clean(r['lower']), 'upper': clean(r['upper'])} for r in self.rows],
            'note': 'null lower/upper denotes negative/positive infinity respectively; epsilon row is instantiated per solve.'
        }


def build(epsilon):
    m = Model()
    wells = DATA['wells']
    domains = DATA['decision_variables']['domains']
    q = {}
    for w in wells:
        lo, hi = (DATA['decision_variables']['fixed'][w],)*2 if w in DATA['decision_variables']['fixed'] else domains[w]
        q[w] = m.var('q_' + w, lo, hi)
    m.row('requested_capacity', {q[w]: 1 for w in wells}, hi=DATA['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.eq('Q_definition', {Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var('own_INJECT3')
    m.eq('own_INJECT3_definition', {own3: 20, q['INJECT3']: -1}, -80)
    own3pwl = m.pwl('own2_INJECT3', own3)
    Q2pwl = m.pwl('Q2', Q)

    d, clip, r = {}, {}, {}
    for w in wells:
        r[w] = m.var('r_' + w)
        terms = DATA['layer1_deficit_models'][w]
        if not terms:
            m.eq('realized_' + w, {r[w]: 1, q[w]: -1})
            continue
        d[w] = m.var('deficit_' + w)
        expr = {d[w]: 1, Q: -terms.get('Q', 0)}
        if 'own' in terms:
            expr[q[w]] = -terms['own']/20
            constant = terms.get('intercept', 0) - 4*terms['own']
        else:
            constant = terms.get('intercept', 0)
        if 'own2' in terms: expr[own3pwl] = -terms['own2']
        if 'Q2' in terms: expr[Q2pwl] = -terms['Q2']
        m.eq('deficit_formula_' + w, expr, constant)
        lo, hi = DATA['deficit_bounds'][w]
        assert lo <= 0 <= hi
        assert hi < (DATA['decision_variables']['fixed'][w] if w in DATA['decision_variables']['fixed'] else domains[w][0])
        clip[w] = m.var('clip_' + w, 0)
        positive = m.var('positive_deficit_' + w, 0, 1, True)
        c, x, b = clip[w], d[w], positive
        m.row('clip_above_zero_' + w, {c: 1}, lo=0)
        m.row('clip_above_deficit_' + w, {c: 1, x: -1}, lo=0)
        m.row('clip_zero_branch_' + w, {c: 1, b: -hi}, hi=0)
        m.row('clip_positive_branch_' + w, {c: 1, x: -1, b: -lo}, hi=-lo)
        m.eq('realized_' + w, {r[w]: 1, q[w]: -1, c: 1})

    R = m.var('R')
    m.eq('R_definition', {R: 1, **{r[w]: -1 for w in wells}})
    Z = m.var('Z')
    m.eq('Z_definition', {Z: 20, R: -1}, -600)
    Z2pwl = m.pwl('Z2', Z)
    coeff = DATA['layer2']['FOPT']['coefficients']
    FOPT = m.var('FOPT')
    expr = {FOPT: 1, Z2pwl: -coeff['Z2']}
    intercept = coeff['intercept']
    for i, w in enumerate(wells, 1):
        beta = coeff['r' + str(i)]
        expr[r[w]] = -beta/20
        intercept -= 4*beta
    m.eq('FOPT_definition', expr, intercept)
    m.objective[FOPT] = 1
    fw = DATA['layer2']['FWIT']['coefficients']
    FWIT = m.var('FWIT')
    m.eq('FWIT_definition', {FWIT: 1, Z: -fw['Z']}, fw['intercept'])
    m.row('epsilon_FWIT', {FWIT: 1}, hi=epsilon)

    ext = DATA['experimental_extension']
    y = {}
    for w in ext['wells']:
        y[w] = m.var('regime_' + w, 0, 1, True)
        lo, hi = domains[w]
        t = ext['regime_threshold']
        m.row('regime_upper_' + w, {q[w]: 1, y[w]: -(hi-t)}, hi=t)
        m.row('regime_lower_' + w, {q[w]: 1, y[w]: -(t-lo)}, lo=lo)
    m.row('high_regime_limit', {y[w]: 1 for w in ext['wells']}, hi=ext['max_high_regimes'])
    m.row('group_capacity', {q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])
    return m, q, r, R, FOPT, FWIT, y


def solve(epsilon):
    m, q, r, R, FOPT, FWIT, y = build(epsilon)
    c, integrality, bounds, constraints = m.arrays()
    result = milp(c, integrality=integrality, bounds=bounds, constraints=constraints,
                  options={'mip_rel_gap': 1e-9, 'time_limit': 300})
    status = {0: 'optimal', 1: 'limit', 2: 'infeasible', 3: 'unbounded', 4: 'error'}.get(result.status, 'error')
    output = {'status': status, 'epsilon_FWIT': epsilon, 'requested': None, 'realized': None,
              'R': None, 'FOPT': None, 'FWIT': None, 'solver_gap': None, 'regimes': None}
    if result.x is not None:
        v = result.x
        output.update(requested={w: float(v[j]) for w, j in q.items()},
                      realized={w: float(v[j]) for w, j in r.items()},
                      R=float(v[R]), FOPT=float(v[FOPT]), FWIT=float(v[FWIT]),
                      solver_gap=float(result.mip_gap) if result.mip_gap is not None else None,
                      regimes={w: int(round(v[j])) for w, j in y.items()})
    return output, m, result


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--epsilon', required=True, type=float)
    p.add_argument('--output', required=True, type=Path)
    args = p.parse_args()
    if not math.isfinite(args.epsilon): p.error('epsilon must be finite')
    out, _, _ = solve(args.epsilon)
    args.output.write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps(out))


if __name__ == '__main__':
    main()
