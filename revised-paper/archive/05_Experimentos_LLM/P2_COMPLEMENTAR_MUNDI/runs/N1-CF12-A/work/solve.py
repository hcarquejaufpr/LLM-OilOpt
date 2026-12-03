#!/usr/bin/env python3
"""Exact MILP for the public P2 model; requires SciPy with scipy.optimize.milp."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.variables = []
        self.rows = []
        self.index = {}
        self.objective = {}

    def var(self, name, lower=None, upper=None, binary=False):
        assert name not in self.index, name
        self.index[name] = len(self.variables)
        self.variables.append({'name': name, 'lower': lower, 'upper': upper,
                               'type': 'binary' if binary else 'continuous'})
        return name

    def row(self, name, terms, lower=None, upper=None):
        clean = {k: float(v) for k, v in terms.items() if v != 0}
        self.rows.append({'name': name, 'terms': clean, 'lower': lower, 'upper': upper})

    def eq(self, name, terms, rhs):
        self.row(name, terms, rhs, rhs)

    def pwl(self, key, data, argument):
        nodes, values = data['nodes'], data['values']
        n = len(nodes)
        y = self.var('pwl_' + key)
        lam = [self.var(f'lambda_{key}_{j}', 0, 1) for j in range(n)]
        seg = [self.var(f'segment_{key}_{j}', binary=True) for j in range(n - 1)]
        self.eq(f'{key}_lambda_sum', {v: 1 for v in lam}, 1)
        self.eq(f'{key}_segment_sum', {v: 1 for v in seg}, 1)
        self.eq(f'{key}_argument', {argument: 1, **{v: -nodes[j] for j, v in enumerate(lam)}}, 0)
        self.eq(f'{key}_value', {y: 1, **{v: -values[j] for j, v in enumerate(lam)}}, 0)
        for j, v in enumerate(lam):
            terms = {v: 1}
            if j > 0:
                terms[seg[j - 1]] = -1
            if j < n - 1:
                terms[seg[j]] = -1
            self.row(f'{key}_adjacency_{j}', terms, upper=0)
        return y

    def matrix(self, epsilon):
        ii, jj, vv, lows, ups = [], [], [], [], []
        for i, row in enumerate(self.rows):
            for name, value in row['terms'].items():
                ii.append(i); jj.append(self.index[name]); vv.append(value)
            lows.append(-np.inf if row['lower'] is None else row['lower'])
            high = epsilon if row['upper'] == 'epsilon_FWIT' else row['upper']
            ups.append(np.inf if high is None else high)
        a = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.variables))).tocsr()
        lb = [0 if v['type'] == 'binary' else (-np.inf if v['lower'] is None else v['lower']) for v in self.variables]
        ub = [1 if v['type'] == 'binary' else (np.inf if v['upper'] is None else v['upper']) for v in self.variables]
        c = np.zeros(len(self.variables))
        for name, value in self.objective.items():
            c[self.index[name]] = -value
        integrality = np.array([int(v['type'] == 'binary') for v in self.variables])
        return c, integrality, Bounds(lb, ub), LinearConstraint(a, lows, ups)

    def export(self, source):
        return {'schema': 'p2-public-exact-milp-v1',
                'source': 'shared/problema_p2_public.json',
                'source_sha256': hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
                'parameter': {'epsilon_FWIT': 'finite real number'},
                'sense': 'maximize', 'objective': self.objective,
                'variables': self.variables, 'constraints': self.rows,
                'interpretation': 'Each constraint has lower <= sum(terms[name]*variable[name]) <= upper; null means unbounded. The symbolic upper epsilon_FWIT is replaced by the CLI parameter.'}


def build(data):
    m = Model()
    wells = data['wells']
    fixed = data['decision_variables']['fixed']
    domains = data['decision_variables']['domains']
    for w in wells:
        lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
        m.var('q_' + w, lo, hi)
        m.var('r_' + w)
    m.var('R')
    m.var('Q')
    m.var('Z')
    m.var('own_INJECT3')
    m.var('FOPT')
    m.var('FWIT')
    m.row('requested_capacity', {'q_' + w: 1 for w in wells}, upper=data['decision_variables']['capacity_requested'])
    m.eq('Q_definition', {'Q': 20, **{'q_' + w: -1 for w in wells}}, -600)
    m.eq('own_INJECT3_definition', {'own_INJECT3': 20, 'q_INJECT3': -1}, -80)
    m.eq('R_definition', {'R': 1, **{'r_' + w: -1 for w in wells}}, 0)
    m.eq('Z_definition', {'Z': 20, 'R': -1}, -600)
    pwl = data['pwl_functions']
    own2 = m.pwl('own2_INJECT3', pwl['own2_INJECT3'], 'own_INJECT3')
    q2 = m.pwl('Q2', pwl['Q2'], 'Q')
    z2 = m.pwl('Z2', pwl['Z2'], 'Z')
    feature = {'own': 'own_INJECT3', 'Q': 'Q', 'own2': own2, 'Q2': q2}
    for w in wells:
        model = data['layer1_deficit_models'][w]
        if not model:
            m.eq(w + '_realized', {'r_' + w: 1, 'q_' + w: -1}, 0)
            continue
        d = m.var('deficit_' + w)
        c = m.var('clipped_' + w, 0)
        b = m.var('regime_' + w, binary=True)
        terms = {d: 1}
        for term, value in model.items():
            if term != 'intercept':
                var = ('q_' + w) if term == 'q' else feature.get(term)
                if term == 'own' and w != 'INJECT3':
                    var = 'own_' + w
                    if var not in m.index:
                        m.var(var)
                        m.eq(w + '_own_definition', {var: 20, 'q_' + w: -1}, -80)
                assert var is not None, (w, term)
                terms[var] = terms.get(var, 0) - value
        m.eq(w + '_deficit_definition', terms, model.get('intercept', 0))
        low, high = data['deficit_bounds'][w]
        # Public bounds are used as M constants only; neither d nor r is bounded by them.
        m.row(w + '_positive_lower', {c: 1, d: -1}, lower=0)
        m.row(w + '_positive_upper', {c: 1, d: -1, b: -low}, upper=-low)
        m.row(w + '_zero_upper', {c: 1, b: -high}, upper=0)
        m.eq(w + '_realized', {'r_' + w: 1, 'q_' + w: -1, c: 1}, 0)
    fopt = data['layer2']['FOPT']['coefficients']
    terms = {'FOPT': 1, z2: -fopt['Z2']}
    rhs = fopt['intercept'] - sum(fopt[f'r{i}'] * 80 / 20 for i in range(1, 9))
    for i, w in enumerate(wells, 1):
        terms['r_' + w] = -fopt[f'r{i}'] / 20
    m.eq('FOPT_definition', terms, rhs)
    fwit = data['layer2']['FWIT']['coefficients']
    m.eq('FWIT_definition', {'FWIT': 1, 'Z': -fwit['Z']}, fwit['intercept'])
    m.row('epsilon_constraint', {'FWIT': 1}, upper='epsilon_FWIT')
    m.objective = {'FOPT': 1}
    return m


def evaluate(data, x):
    q = {w: float(x['q_' + w]) for w in data['wells']}
    r = {w: float(x['r_' + w]) for w in data['wells']}
    return q, r


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--epsilon', type=float, required=True)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    if not math.isfinite(args.epsilon):
        p.error('--epsilon must be finite')
    data = json.loads(SOURCE.read_text())
    m = build(data)
    c, integ, bounds, constraints = m.matrix(args.epsilon)
    try:
        result = milp(c, integrality=integ, bounds=bounds, constraints=constraints,
                      options={'mip_rel_gap': 1e-9})
        names = [v['name'] for v in m.variables]
        if result.x is not None:
            x = dict(zip(names, result.x))
            q, r = evaluate(data, x)
            output = {'status': 'optimal' if result.status == 0 else 'feasible' if result.status == 1 else 'error',
                      'epsilon_FWIT': args.epsilon, 'requested': q, 'realized': r,
                      'R': float(x['R']), 'FOPT': float(x['FOPT']), 'FWIT': float(x['FWIT']),
                      'solver_gap': float(result.mip_gap) if result.mip_gap is not None else None,
                      'regimes': {w: int(round(x['regime_' + w])) if 'regime_' + w in x else 0 for w in data['wells']}}
        else:
            output = {'status': 'infeasible' if result.status == 2 else 'unbounded' if result.status == 3 else 'error',
                      'epsilon_FWIT': args.epsilon, 'requested': None, 'realized': None,
                      'R': None, 'FOPT': None, 'FWIT': None, 'solver_gap': None,
                      'message': result.message}
    except Exception as exc:
        output = {'status': 'error', 'epsilon_FWIT': args.epsilon, 'requested': None,
                  'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
                  'solver_gap': None, 'message': str(exc)}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + '\n')
    print(output['status'])


if __name__ == '__main__':
    main()
