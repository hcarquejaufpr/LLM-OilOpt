#!/usr/bin/env python3
"""Exact MILP for the public P2 piecewise-linear problem and its experimental extension."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.variables = []
        self.rows = []
        self.objective = {}
        self.objective_constant = 0.0

    def var(self, name, lb=-math.inf, ub=math.inf, binary=False):
        k = len(self.variables)
        self.variables.append({'name': name, 'lb': lb, 'ub': ub,
                               'type': 'binary' if binary else 'continuous'})
        return k

    def row(self, name, terms, lb=-math.inf, ub=math.inf):
        merged = {}
        for k, a in terms.items():
            merged[k] = merged.get(k, 0.0) + a
        self.rows.append({'name': name,
                          'terms': {str(k): a for k, a in merged.items() if a != 0},
                          'lb': lb, 'ub': ub})

    def equality(self, name, terms, rhs):
        self.row(name, terms, rhs, rhs)

    def export(self, epsilon):
        def serial_bound(x):
            return x if math.isfinite(x) else None
        return {
            'schema': 'p2-experimental-exact-milp-v1',
            'source': 'shared/problema_p2_public.json',
            'epsilon_FWIT': epsilon,
            'objective': {'sense': 'maximize', 'constant': self.objective_constant,
                          'terms': {str(k): v for k, v in self.objective.items()}},
            'variables': [{**v, 'lb': serial_bound(v['lb']),
                           'ub': serial_bound(v['ub'])} for v in self.variables],
            'constraints': [{**row, 'lb': serial_bound(row['lb']),
                             'ub': serial_bound(row['ub'])} for row in self.rows],
            'notes': ['Binary segment selection exactly interpolates consecutive public nodes.',
                      'Clipping uses three branch binaries with valid Big-M constants.',
                      'Experimental regime restrictions are included.']}

    def solve(self):
        n = len(self.variables)
        rr, cc, vv = [], [], []
        for j, row in enumerate(self.rows):
            for k, a in row['terms'].items():
                rr.append(j); cc.append(int(k)); vv.append(a)
        A = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), n)).tocsr()
        lb = np.array([r['lb'] for r in self.rows], dtype=float)
        ub = np.array([r['ub'] for r in self.rows], dtype=float)
        c = np.zeros(n)
        for k, a in self.objective.items():
            c[k] = -a
        integrality = np.array([int(v['type'] == 'binary') for v in self.variables])
        vlo = np.array([v['lb'] for v in self.variables], dtype=float)
        vhi = np.array([v['ub'] for v in self.variables], dtype=float)
        return milp(c, integrality=integrality, bounds=Bounds(vlo, vhi),
                    constraints=LinearConstraint(A, lb, ub),
                    options={'mip_rel_gap': 1e-9})


def add_pwl(m, label, x, nodes, values):
    """Disjunctive segment interpolation, including both shared-node choices."""
    z = [m.var(f'{label}.segment.{j}', 0, 1, True) for j in range(len(nodes)-1)]
    t = [m.var(f'{label}.fraction.{j}', 0, 1) for j in range(len(nodes)-1)]
    f = m.var(f'{label}.value')
    m.equality(f'{label}.select_one', {k: 1 for k in z}, 1)
    for j in range(len(z)):
        m.row(f'{label}.fraction_active.{j}', {t[j]: 1, z[j]: -1}, ub=0)
    x_terms = {x: 1}
    f_terms = {f: 1}
    for j in range(len(z)):
        x_terms[z[j]] = -nodes[j]
        x_terms[t[j]] = -(nodes[j+1] - nodes[j])
        f_terms[z[j]] = -values[j]
        f_terms[t[j]] = -(values[j+1] - values[j])
    m.equality(f'{label}.argument', x_terms, 0)
    m.equality(f'{label}.ordinate', f_terms, 0)
    return f


def add_clip(m, name, q, d, c, qlo, qhi, dlo, dhi):
    """c=clip(d,0,q). Bounds enter only in inactive-branch Big-M values."""
    b0 = m.var(f'{name}.clip_low', 0, 1, True)
    b1 = m.var(f'{name}.clip_middle', 0, 1, True)
    b2 = m.var(f'{name}.clip_high', 0, 1, True)
    m.equality(f'{name}.clip_select', {b0: 1, b1: 1, b2: 1}, 1)
    m.row(f'{name}.clip_nonnegative', {c: 1}, lb=0)
    m.row(f'{name}.clip_at_most_q', {c: 1, q: -1}, ub=0)
    # Low: d<=0, c=0.
    M_pos = max(1, dhi)
    m.row(f'{name}.low_d', {d: 1, b0: M_pos}, ub=M_pos)
    m.row(f'{name}.low_c', {c: 1, b0: qhi}, ub=qhi)
    # Middle: 0<=d<=q, c=d.
    M_neg = max(1, -dlo)
    m.row(f'{name}.middle_d_lower', {d: 1, b1: -M_neg}, lb=-M_neg)
    M_dq = max(1, dhi-qlo)
    m.row(f'{name}.middle_d_upper', {d: 1, q: -1, b1: M_dq}, ub=M_dq)
    M_cd = qhi - dlo
    m.row(f'{name}.middle_c_minus_d', {c: 1, d: -1, b1: M_cd}, ub=M_cd)
    M_dc = M_pos
    m.row(f'{name}.middle_d_minus_c', {d: 1, c: -1, b1: M_dc}, ub=M_dc)
    # High: d>=q, c=q.
    M_qd = qhi - dlo
    m.row(f'{name}.high_d', {q: 1, d: -1, b2: M_qd}, ub=M_qd)
    m.row(f'{name}.high_c', {q: 1, c: -1, b2: qhi}, ub=qhi)


def build(epsilon, data):
    m = Model()
    names = data['wells']
    fixed = data['decision_variables']['fixed']
    domains = data['decision_variables']['domains']
    q = {}
    for name in names:
        lo, hi = (fixed[name], fixed[name]) if name in fixed else domains[name]
        q[name] = m.var(f'q.{name}', lo, hi)
    m.row('requested_capacity', {v: 1 for v in q.values()},
          ub=data['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.equality('Q_definition', {Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var('own.INJECT3')
    m.equality('own3_definition', {own3: 20, q['INJECT3']: -1}, -80)
    pwl = data['pwl_functions']
    own2 = add_pwl(m, 'own2_INJECT3', own3, **{k: pwl['own2_INJECT3'][k] for k in ('nodes','values')})
    Q2 = add_pwl(m, 'Q2', Q, **{k: pwl['Q2'][k] for k in ('nodes','values')})
    d, r, clip = {}, {}, {}
    for name in names:
        model = data['layer1_deficit_models'][name]
        d[name] = m.var(f'deficit.{name}')
        terms = {d[name]: 1}
        constant = model.get('intercept', 0)
        if 'Q' in model:
            terms[Q] = -model['Q']
        if 'own' in model:
            terms[q[name]] = -model['own']/20
            constant -= model['own']*80/20
        if 'own2' in model:
            terms[own2] = -model['own2']
        if 'Q2' in model:
            terms[Q2] = -model['Q2']
        m.equality(f'deficit_definition.{name}', terms, constant)
        clip[name] = m.var(f'clip.{name}')
        r[name] = m.var(f'r.{name}')
        m.equality(f'realized_definition.{name}',
                   {r[name]: 1, q[name]: -1, clip[name]: 1}, 0)
        qlo, qhi = (fixed[name], fixed[name]) if name in fixed else domains[name]
        dlo, dhi = data['deficit_bounds'][name]
        add_clip(m, name, q[name], d[name], clip[name], qlo, qhi, dlo, dhi)
    Z = m.var('Z')
    m.equality('Z_definition', {Z: 20, **{v: -1 for v in r.values()}}, -600)
    Z2 = add_pwl(m, 'Z2', Z, **{k: pwl['Z2'][k] for k in ('nodes','values')})
    oc = data['layer2']['FOPT']['coefficients']
    m.objective_constant = oc['intercept'] - 4*sum(oc[f'r{i}'] for i in range(1,9))
    m.objective = {r[name]: oc[f'r{i}']/20 for i, name in enumerate(names, 1)}
    m.objective[Z2] = oc['Z2']
    wc = data['layer2']['FWIT']['coefficients']
    m.row('FWIT_at_most_epsilon', {Z: wc['Z']},
          ub=epsilon-wc['intercept'])
    exp = data['experimental_extension']
    regimes = {}
    for name in exp['wells']:
        y = m.var(f'regime.{name}', 0, 1, True)
        regimes[name] = y
        lo, hi = domains[name]
        threshold = exp['regime_threshold']
        # y=0: q<=threshold; y=1: q>=threshold.
        m.row(f'regime_upper.{name}', {q[name]: 1, y: -(hi-threshold)}, ub=threshold)
        m.row(f'regime_lower.{name}', {q[name]: 1, y: -(threshold-lo)}, lb=lo)
    m.row('experimental_group_capacity', {q[name]: 1 for name in exp['wells']},
          ub=exp['group_capacity'])
    m.row('experimental_max_high', {v: 1 for v in regimes.values()},
          ub=exp['max_high_regimes'])
    return m, q, r, regimes


def evaluate_pwl(x, nodes, values):
    for j in range(len(nodes)-1):
        if x <= nodes[j+1] + 1e-8:
            return values[j] + (values[j+1]-values[j])*(x-nodes[j])/(nodes[j+1]-nodes[j])
    raise ValueError('PWL argument outside public nodes')


def evaluate(q, data):
    names = data['wells']
    Q = (sum(q.values())-600)/20
    p = data['pwl_functions']
    own3 = (q['INJECT3']-80)/20
    o2 = evaluate_pwl(own3, **{k: p['own2_INJECT3'][k] for k in ('nodes','values')})
    Q2 = evaluate_pwl(Q, **{k: p['Q2'][k] for k in ('nodes','values')})
    realized = {}
    for name in names:
        a = data['layer1_deficit_models'][name]
        own = (q[name]-80)/20
        d = a.get('intercept',0) + a.get('own',0)*own + a.get('Q',0)*Q + a.get('own2',0)*o2 + a.get('Q2',0)*Q2
        realized[name] = q[name] - min(max(d,0),q[name])
    Z = (sum(realized.values())-600)/20
    Z2 = evaluate_pwl(Z, **{k: p['Z2'][k] for k in ('nodes','values')})
    oc = data['layer2']['FOPT']['coefficients']
    FOPT = oc['intercept'] + sum(oc[f'r{i}']*(realized[name]-80)/20 for i,name in enumerate(names,1)) + oc['Z2']*Z2
    wc = data['layer2']['FWIT']['coefficients']
    FWIT = wc['intercept'] + wc['Z']*Z
    return realized, FOPT, FWIT


def run(epsilon, output):
    with DATA.open() as f:
        data = json.load(f)
    base = {'status': 'error', 'epsilon_FWIT': epsilon, 'requested': None,
            'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
            'solver_gap': None, 'regimes': None}
    try:
        if not math.isfinite(epsilon):
            raise ValueError('epsilon must be finite')
        m,q,r,regimes = build(epsilon,data)
        result = m.solve()
        if result.status == 0 and result.x is not None:
            requested = {name: float(result.x[k]) for name,k in q.items()}
            realized,FOPT,FWIT = evaluate(requested,data)
            # Recompute all nonlinear-looking terms from the public interpolation,
            # independent of auxiliary MILP variable values.
            base.update(status='optimal', requested=requested, realized=realized,
                        R=sum(realized.values()), FOPT=FOPT, FWIT=FWIT,
                        solver_gap=float(result.mip_gap),
                        regimes={name: int(round(result.x[k])) for name,k in regimes.items()})
            if FWIT > epsilon + 1e-5:
                raise RuntimeError(f'solver returned FWIT above epsilon by {FWIT-epsilon}')
        elif result.status == 2:
            base['status'] = 'infeasible'
        elif result.status == 3:
            base['status'] = 'unbounded'
        else:
            base['status'] = 'limit_or_error'
            base['error'] = result.message
    except Exception as exc:
        base.update(status='error', requested=None, realized=None, R=None,
                    FOPT=None, FWIT=None, solver_gap=None, regimes=None,
                    error=str(exc))
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(base, indent=2, allow_nan=False) + '\n')
    return base


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--epsilon', required=True, type=float)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    result = run(args.epsilon,args.output)
    print(result['status'])


if __name__ == '__main__':
    main()
