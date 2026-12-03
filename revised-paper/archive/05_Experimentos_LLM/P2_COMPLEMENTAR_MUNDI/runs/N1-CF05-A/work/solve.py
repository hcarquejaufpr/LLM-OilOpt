#!/usr/bin/env python3
"""Exact graph MILP for the public P2 problem (SciPy/HiGHS)."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'shared' / 'problema_p2_public.json'
WELLS = [f'INJECT{i}' for i in range(1, 9)]


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality, self.rows = [], [], [], [], []
        self.objective = {}

    def var(self, name, lb=-math.inf, ub=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lb)
        self.ub.append(1.0 if binary else ub)
        self.integrality.append(1 if binary else 0)
        return k

    def row(self, name, terms, lb=-math.inf, ub=math.inf):
        terms = {int(k): float(v) for k, v in terms.items() if v != 0}
        self.rows.append((name, terms, float(lb), float(ub)))

    def pwl(self, name, arg, nodes, values):
        assert len(nodes) == len(values) and len(nodes) >= 2
        assert all(a < b for a, b in zip(nodes, nodes[1:]))
        lam = [self.var(f'{name}.lambda.{k}', 0, 1) for k in range(len(nodes))]
        seg = [self.var(f'{name}.segment.{j}', binary=True) for j in range(len(nodes)-1)]
        val = self.var(name)
        self.row(f'{name}.lambda_sum', {k: 1 for k in lam}, 1, 1)
        self.row(f'{name}.segment_sum', {k: 1 for k in seg}, 1, 1)
        for k, l in enumerate(lam):
            terms = {l: 1}
            if k > 0:
                terms[seg[k-1]] = -1
            if k < len(seg):
                terms[seg[k]] = -1
            self.row(f'{name}.adjacency.{k}', terms, ub=0)
        self.row(f'{name}.argument', {arg: 1, **{l: -v for l, v in zip(lam, nodes)}}, 0, 0)
        self.row(f'{name}.value', {val: 1, **{l: -v for l, v in zip(lam, values)}}, 0, 0)
        return val

    def arrays(self):
        rr, cc, dd = [], [], []
        for i, (_, terms, _, _) in enumerate(self.rows):
            for j, v in terms.items():
                rr.append(i); cc.append(j); dd.append(v)
        A = coo_matrix((dd, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return A, np.array([r[2] for r in self.rows]), np.array([r[3] for r in self.rows])

    def export(self, epsilon, source_sha):
        return {
            'schema': 'p2-exact-milp-v1', 'source': 'shared/problema_p2_public.json',
            'source_sha256': source_sha, 'epsilon_FWIT': epsilon,
            'objective_sense': 'maximize', 'objective_constant': self.objective_constant,
            'objective_terms': {self.names[k]: v for k, v in self.objective.items()},
            'variables': [{'name': n, 'lower': finite_or_null(l), 'upper': finite_or_null(u),
                           'type': 'binary' if t else 'continuous'}
                          for n, l, u, t in zip(self.names, self.lb, self.ub, self.integrality)],
            'constraints': [{'name': n, 'terms': {self.names[k]: v for k, v in terms.items()},
                             'lower': finite_or_null(l), 'upper': finite_or_null(u)}
                            for n, terms, l, u in self.rows],
            'notes': ['The FWIT row upper bound is the epsilon parameter.',
                      'Auxiliary deficit and realized bounds occur only in validated Big-M constants.',
                      'PWL graph values are the literal public values.']
        }


def finite_or_null(v):
    return float(v) if math.isfinite(v) else None


def build(p, epsilon):
    m = Model()
    domains = p['decision_variables']['domains']
    q = {}
    for w in WELLS:
        if w in p['decision_variables']['fixed']:
            q[w] = m.var(f'q.{w}', p['decision_variables']['fixed'][w], p['decision_variables']['fixed'][w])
        else:
            q[w] = m.var(f'q.{w}', *domains[w])
    m.row('requested_capacity', {v: 1 for v in q.values()}, ub=p['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.row('Q_definition', {Q: 20, **{v: -1 for v in q.values()}}, -600, -600)
    own3 = m.var('own.INJECT3')
    m.row('own3_definition', {own3: 20, q['INJECT3']: -1}, -80, -80)
    pw = p['pwl_functions']
    own2 = m.pwl('own2_INJECT3', own3, **{k: pw['own2_INJECT3'][k] for k in ('nodes','values')})
    Q2 = m.pwl('Q2', Q, **{k: pw['Q2'][k] for k in ('nodes','values')})
    r, regime = {}, {}
    for w in WELLS:
        model = p['layer1_deficit_models'][w]
        r[w] = m.var(f'r.{w}')
        if not model:
            m.row(f'realized.{w}', {r[w]: 1, q[w]: -1}, 0, 0)
            continue
        d = m.var(f'deficit.{w}')
        terms = {d: 1}
        for feature, variable in [('Q', Q), ('own2', own2), ('Q2', Q2)]:
            if feature in model:
                terms[variable] = terms.get(variable, 0) - model[feature]
        if 'own' in model:
            terms[q[w]] = terms.get(q[w], 0) - model['own']/20
            intercept = model.get('intercept', 0) - 4*model['own']
        else:
            intercept = model.get('intercept', 0)
        m.row(f'deficit_definition.{w}', terms, intercept, intercept)
        lo, hi = p['deficit_bounds'][w]
        qmin = p['decision_variables']['fixed'].get(w, domains.get(w, [None])[0])
        if not (lo <= 0 <= hi and hi < qmin):
            raise ValueError(f'Invalid clipping Big-M validation for {w}')
        t = m.var(f'clipped_deficit.{w}', 0)
        b = m.var(f'regime.{w}', binary=True)
        regime[w] = b
        m.row(f'clip_lower_deficit.{w}', {t: 1, d: -1}, lb=0)
        m.row(f'clip_upper_positive.{w}', {t: 1, b: -hi}, ub=0)
        m.row(f'clip_upper_deficit.{w}', {t: 1, d: -1, b: -lo}, ub=-lo)
        m.row(f'realized.{w}', {r[w]: 1, q[w]: -1, t: 1}, 0, 0)
    Z = m.var('Z')
    m.row('Z_definition', {Z: 20, **{v: -1 for v in r.values()}}, -600, -600)
    Z2 = m.pwl('Z2', Z, **{k: pw['Z2'][k] for k in ('nodes','values')})
    f = p['layer2']['FOPT']['coefficients']
    m.objective_constant = f['intercept'] - 4*sum(f[f'r{i}'] for i in range(1, 9))
    m.objective = {r[w]: f[f'r{i}']/20 for i, w in enumerate(WELLS, 1)}
    m.objective[Z2] = f['Z2']
    fw = p['layer2']['FWIT']['coefficients']
    m.row('FWIT_limit', {Z: fw['Z']}, ub=epsilon-fw['intercept'])
    return m, q, r, regime


def interpolate(x, nodes, values):
    if x < nodes[0]-1e-7 or x > nodes[-1]+1e-7:
        raise ValueError('PWL argument outside public nodes')
    x = max(nodes[0], min(nodes[-1], x))
    for i in range(len(nodes)-1):
        if x <= nodes[i+1]:
            a = (x-nodes[i])/(nodes[i+1]-nodes[i])
            return values[i]*(1-a)+values[i+1]*a
    return values[-1]


def evaluate(p, requested):
    Q = (sum(requested.values())-600)/20
    own3 = (requested['INJECT3']-80)/20
    pw = p['pwl_functions']
    own2 = interpolate(own3, **{k: pw['own2_INJECT3'][k] for k in ('nodes','values')})
    Q2 = interpolate(Q, **{k: pw['Q2'][k] for k in ('nodes','values')})
    realized, deficits = {}, {}
    for w in WELLS:
        co = p['layer1_deficit_models'][w]
        d = co.get('intercept', 0)+co.get('Q', 0)*Q+co.get('own', 0)*(requested[w]-80)/20+co.get('own2', 0)*own2+co.get('Q2', 0)*Q2
        deficits[w] = d
        realized[w] = requested[w]-min(max(d, 0), requested[w])
    R = sum(realized.values())
    Z = (R-600)/20
    Z2 = interpolate(Z, **{k: pw['Z2'][k] for k in ('nodes','values')})
    f = p['layer2']['FOPT']['coefficients']
    FOPT = f['intercept']+sum(f[f'r{i}']*(realized[w]-80)/20 for i, w in enumerate(WELLS, 1))+f['Z2']*Z2
    fw = p['layer2']['FWIT']['coefficients']
    FWIT = fw['intercept']+fw['Z']*Z
    return realized, R, FOPT, FWIT, deficits


def solve(epsilon, export_model=None):
    if not math.isfinite(epsilon):
        raise ValueError('epsilon must be finite')
    source_bytes = SOURCE.read_bytes()
    p = json.loads(source_bytes)
    m, q, r, regime = build(p, epsilon)
    if export_model:
        Path(export_model).write_text(json.dumps(m.export(epsilon, hashlib.sha256(source_bytes).hexdigest()), indent=2)+'\n')
    A, lower, upper = m.arrays()
    c = np.zeros(len(m.names))
    for k, v in m.objective.items():
        c[k] = -v
    result = milp(c, integrality=np.array(m.integrality), bounds=Bounds(m.lb, m.ub),
                  constraints=LinearConstraint(A, lower, upper),
                  options={'mip_rel_gap': 1e-9})
    statuses = {0: 'optimal', 1: 'limit', 2: 'infeasible', 3: 'unbounded', 4: 'error'}
    output = {'status': statuses.get(result.status, 'error'), 'epsilon_FWIT': epsilon,
              'requested': None, 'realized': None, 'R': None, 'FOPT': None,
              'FWIT': None, 'solver_gap': None, 'regimes': None}
    if result.x is not None:
        x = result.x
        requested = {w: float(x[k]) for w, k in q.items()}
        realized, R, FOPT, FWIT, deficits = evaluate(p, requested)
        output.update(requested=requested, realized=realized, R=R, FOPT=FOPT, FWIT=FWIT,
                      solver_gap=finite_or_null(getattr(result, 'mip_gap', math.nan)),
                      regimes={w: (int(round(x[regime[w]])) if w in regime else 0) for w in WELLS})
        output['validation'] = {'max_realized_residual': max(abs(realized[w]-x[r[w]]) for w in WELLS),
                                'requested_capacity_slack': p['decision_variables']['capacity_requested']-sum(requested.values()),
                                'FWIT_slack': epsilon-FWIT,
                                'regime_consistent': all((deficits[w] >= -1e-6 if output['regimes'][w] else deficits[w] <= 1e-6) for w in regime)}
    output['solver_message'] = result.message
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--export-model', type=Path)
    args = parser.parse_args()
    try:
        out = solve(args.epsilon, args.export_model)
    except Exception as exc:
        out = {'status': 'error', 'epsilon_FWIT': args.epsilon if math.isfinite(args.epsilon) else None, 'requested': None, 'realized': None,
               'R': None, 'FOPT': None, 'FWIT': None, 'solver_gap': None, 'regimes': None,
               'error': f'{type(exc).__name__}: {exc}'}
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    if out['status'] not in ('optimal', 'infeasible'):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
