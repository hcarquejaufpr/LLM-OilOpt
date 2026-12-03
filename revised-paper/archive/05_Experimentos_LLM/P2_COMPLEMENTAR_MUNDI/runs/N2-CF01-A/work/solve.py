#!/usr/bin/env python3
"""Exact MILP for the public P2 problem. Requires scipy and numpy."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'shared' / 'problema_p2_public.json'
EPS = 'epsilon_FWIT'


class Model:
    def __init__(self):
        self.variables = []
        self.constraints = []
        self.objective = {}

    def var(self, name, lb=None, ub=None, binary=False):
        k = len(self.variables)
        self.variables.append({'name': name, 'lb': lb, 'ub': ub,
                               'type': 'binary' if binary else 'continuous'})
        return k

    def row(self, name, terms, sense, rhs):
        merged = {}
        for k, a in terms:
            merged[k] = merged.get(k, 0.0) + float(a)
        self.constraints.append({'name': name, 'terms': {str(k): v for k, v in merged.items() if v},
                                 'sense': sense, 'rhs': rhs})

    def pwl(self, name, x, nodes, values):
        """One selected segment; theta interpolates between its endpoints."""
        f = self.var(name + '_value')
        n = len(nodes) - 1
        z = [self.var(f'{name}_segment_{s}', binary=True) for s in range(n)]
        t = [self.var(f'{name}_fraction_{s}', lb=0, ub=1) for s in range(n)]
        self.row(name + '_one_segment', [(v, 1) for v in z], '=', 1)
        for s in range(n):
            self.row(f'{name}_fraction_limit_{s}', [(t[s], 1), (z[s], -1)], '<=', 0)
        self.row(name + '_argument', [(x, 1)] +
                 [(z[s], -nodes[s]) for s in range(n)] +
                 [(t[s], -(nodes[s + 1] - nodes[s])) for s in range(n)], '=', 0)
        self.row(name + '_ordinate', [(f, 1)] +
                 [(z[s], -values[s]) for s in range(n)] +
                 [(t[s], -(values[s + 1] - values[s])) for s in range(n)], '=', 0)
        return f

    def solve(self, epsilon):
        n = len(self.variables)
        c = np.zeros(n)
        for k, v in self.objective.items():
            c[int(k)] = -v
        lower = np.array([-np.inf if v['lb'] is None else v['lb'] for v in self.variables])
        upper = np.array([np.inf if v['ub'] is None else v['ub'] for v in self.variables])
        integrality = np.array([int(v['type'] == 'binary') for v in self.variables])
        rr, cc, vv, lo, hi = [], [], [], [], []
        for j, row in enumerate(self.constraints):
            for k, a in row['terms'].items():
                rr.append(j); cc.append(int(k)); vv.append(a)
            rhs = epsilon if row['rhs'] == EPS else row['rhs']
            lo.append(rhs if row['sense'] in ('=', '>=') else -np.inf)
            hi.append(rhs if row['sense'] in ('=', '<=') else np.inf)
        A = coo_matrix((vv, (rr, cc)), shape=(len(self.constraints), n)).tocsr()
        return milp(c, integrality=integrality, bounds=Bounds(lower, upper),
                    constraints=LinearConstraint(A, lo, hi),
                    options={'mip_rel_gap': 1e-9})

    def export(self):
        return {'schema': 'p2-exact-milp-v1', 'source': 'shared/problema_p2_public.json',
                'parameter': {'name': EPS, 'constraint_rhs': EPS},
                'objective': {'sense': 'maximize', 'terms': self.objective},
                'variables': self.variables, 'constraints': self.constraints}


def build(p):
    m = Model()
    wells = p['wells']
    domains = p['decision_variables']['domains']
    q = {}
    for w in wells:
        if w in p['decision_variables']['fixed']:
            val = p['decision_variables']['fixed'][w]
            q[w] = m.var('q_' + w, lb=val, ub=val)
        else:
            q[w] = m.var('q_' + w, lb=domains[w][0], ub=domains[w][1])
    m.row('requested_capacity', [(q[w], 1) for w in wells], '<=', p['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.row('Q_definition', [(Q, 20)] + [(q[w], -1) for w in wells], '=', -600)
    own3 = m.var('own_INJECT3')
    m.row('own_INJECT3_definition', [(own3, 20), (q['INJECT3'], -1)], '=', -80)
    spec = p['pwl_functions']['own2_INJECT3']
    own2_pwl = m.pwl('own2_INJECT3', own3, spec['nodes'], spec['values'])
    spec = p['pwl_functions']['Q2']
    Q2 = m.pwl('Q2', Q, spec['nodes'], spec['values'])

    d, clip, r = {}, {}, {}
    for w in wells:
        terms = p['layer1_deficit_models'][w]
        d[w] = m.var('deficit_' + w)
        own_coeff = terms.get('own', 0) / 20
        # d = intercept + own*(q-80)/20 + Q*Q + own2*PWL + Q2*PWL
        expression = [(d[w], 1), (q[w], -own_coeff),
                      (Q, -terms.get('Q', 0)),
                      (own2_pwl, -terms.get('own2', 0)),
                      (Q2, -terms.get('Q2', 0))]
        m.row('deficit_definition_' + w, expression, '=', terms.get('intercept', 0) - 80 * own_coeff)
        clip[w] = m.var('clip_' + w, lb=0)
        L, U = p['deficit_bounds'][w]
        # c=max(d,0). Public U < minimum q, so this equals clip(d,0,q).
        if L == U == 0:
            m.row('zero_clip_' + w, [(clip[w], 1)], '=', 0)
        else:
            b = m.var('positive_deficit_' + w, binary=True)
            m.row('clip_lower_' + w, [(clip[w], 1), (d[w], -1)], '>=', 0)
            m.row('clip_upper_positive_' + w, [(clip[w], 1), (d[w], -1), (b, -L)], '<=', -L)
            m.row('clip_upper_zero_' + w, [(clip[w], 1), (b, -U)], '<=', 0)
        r[w] = m.var('r_' + w)
        m.row('realized_definition_' + w, [(r[w], 1), (q[w], -1), (clip[w], 1)], '=', 0)

    Z = m.var('Z')
    m.row('Z_definition', [(Z, 20)] + [(r[w], -1) for w in wells], '=', -600)
    spec = p['pwl_functions']['Z2']
    Z2 = m.pwl('Z2', Z, spec['nodes'], spec['values'])
    fopt = m.var('FOPT')
    coeff = p['layer2']['FOPT']['coefficients']
    m.row('FOPT_definition', [(fopt, 1)] + [(r[w], -coeff['r' + str(i)] / 20) for i, w in enumerate(wells, 1)] +
          [(Z2, -coeff['Z2'])], '=', coeff['intercept'] - 80 / 20 * sum(coeff['r' + str(i)] for i in range(1, 9)))
    fwit = m.var('FWIT')
    coeff_w = p['layer2']['FWIT']['coefficients']
    m.row('FWIT_definition', [(fwit, 1), (Z, -coeff_w['Z'])], '=', coeff_w['intercept'])
    m.row('epsilon_limit', [(fwit, 1)], '<=', EPS)
    m.objective = {str(fopt): 1.0}

    ext = p.get('experimental_extension')
    regimes = {}
    if ext:
        for w in ext['wells']:
            y = m.var('regime_' + w, binary=True)
            regimes[w] = y
            l, u = domains[w]
            T = ext['regime_threshold']
            m.row('regime_upper_' + w, [(q[w], 1), (y, -(u - T))], '<=', T)
            m.row('regime_lower_' + w, [(q[w], 1), (y, -(T - l))], '>=', l)
        m.row('regime_group_capacity', [(q[w], 1) for w in ext['wells']], '<=', ext['group_capacity'])
        m.row('max_high_regimes', [(regimes[w], 1) for w in ext['wells']], '<=', ext['max_high_regimes'])
    return m, q, r, fopt, fwit, regimes


def result_json(p, m, ids, epsilon, res):
    q, r, fopt, fwit, regimes = ids
    statuses = {0: 'optimal', 1: 'limit', 2: 'infeasible', 3: 'unbounded', 4: 'error'}
    out = {'status': statuses.get(res.status, 'error'), 'epsilon_FWIT': epsilon,
           'requested': None, 'realized': None, 'R': None, 'FOPT': None,
           'FWIT': None, 'solver_gap': None}
    if res.x is not None:
        x = res.x
        out['requested'] = {w: float(x[q[w]]) for w in p['wells']}
        out['realized'] = {w: float(x[r[w]]) for w in p['wells']}
        out['R'] = float(sum(x[r[w]] for w in p['wells']))
        out['FOPT'] = float(x[fopt])
        out['FWIT'] = float(x[fwit])
        out['solver_gap'] = float(res.mip_gap) if getattr(res, 'mip_gap', None) is not None else None
        if regimes:
            out['regimes'] = {w: int(round(x[k])) for w, k in regimes.items()}
    out['solver_message'] = str(res.message)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--epsilon', type=float, required=True)
    ap.add_argument('--output', required=True)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error('epsilon must be finite')
    p = json.loads(DATA.read_text())
    m, *ids = build(p)
    res = m.solve(args.epsilon)
    out = result_json(p, m, ids, args.epsilon, res)
    Path(args.output).write_text(json.dumps(out, indent=2, allow_nan=False) + '\n')
    print(out['status'])


if __name__ == '__main__':
    main()
