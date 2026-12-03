#!/usr/bin/env python3
"""Exact mixed-integer linear model of the public P2 problem (SciPy/HiGHS)."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

SOURCE = Path(__file__).resolve().parent / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.variables = []
        self.rows = []
        self.objective = {}

    def var(self, name, lb=-math.inf, ub=math.inf, binary=False):
        i = len(self.variables)
        self.variables.append(dict(name=name, lb=lb, ub=ub, integrality=int(binary)))
        return i

    def row(self, name, terms, lb=-math.inf, ub=math.inf):
        co = {}
        for i, value in terms.items():
            co[i] = co.get(i, 0.0) + value
        self.rows.append(dict(name=name, coefficients={str(i): float(v) for i, v in co.items() if v}, lb=float(lb), ub=float(ub)))

    def solve(self):
        n = len(self.variables)
        c = np.zeros(n)
        for i, v in self.objective.items():
            c[i] = v
        rowid, colid, data = [], [], []
        for j, row in enumerate(self.rows):
            for i, value in row['coefficients'].items():
                rowid.append(j); colid.append(int(i)); data.append(value)
        a = coo_matrix((data, (rowid, colid)), shape=(len(self.rows), n)).tocsr()
        result = milp(c, integrality=np.array([v['integrality'] for v in self.variables]),
                      bounds=Bounds([v['lb'] for v in self.variables], [v['ub'] for v in self.variables]),
                      constraints=LinearConstraint(a, [r['lb'] for r in self.rows], [r['ub'] for r in self.rows]),
                      options={'mip_rel_gap': 1e-9})
        return result


def pwl(model, name, x, nodes, values):
    """Exactly one segment, with its own continuous local interpolation weight."""
    assert len(nodes) == len(values) and all(a < b for a, b in zip(nodes, nodes[1:]))
    y = model.var(name + '_value', min(values), max(values))
    b = [model.var(f'{name}_segment_{j}', 0, 1, True) for j in range(len(nodes)-1)]
    t = [model.var(f'{name}_weight_{j}', 0, 1) for j in range(len(b))]
    model.row(name + '_one_segment', {i: 1 for i in b}, 1, 1)
    for j, (bj, tj) in enumerate(zip(b, t)):
        model.row(f'{name}_weight_gate_{j}', {tj: 1, bj: -1}, ub=0)
    xr = {x: 1}
    yr = {y: 1}
    for j, (bj, tj) in enumerate(zip(b, t)):
        xr[bj] = -nodes[j]; xr[tj] = -(nodes[j+1]-nodes[j])
        yr[bj] = -values[j]; yr[tj] = -(values[j+1]-values[j])
    model.row(name + '_argument', xr, 0, 0)
    model.row(name + '_ordinate', yr, 0, 0)
    return y


def build(data, epsilon):
    m = Model()
    wells = data['wells']
    domains = data['decision_variables']['domains']
    q = {}
    for name in wells:
        lo, hi = ([data['decision_variables']['fixed'][name]]*2 if name in data['decision_variables']['fixed'] else domains[name])
        q[name] = m.var('q_' + name, lo, hi)
    m.row('requested_capacity', {i: 1 for i in q.values()}, ub=data['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.row('Q_definition', {Q: 20, **{i: -1 for i in q.values()}}, -600, -600)
    own3 = m.var('own_INJECT3')
    m.row('own_INJECT3_definition', {own3: 20, q['INJECT3']: -1}, -80, -80)
    f = data['pwl_functions']
    own2 = pwl(m, 'own2_INJECT3', own3, f['own2_INJECT3']['nodes'], f['own2_INJECT3']['values'])
    Q2 = pwl(m, 'Q2', Q, f['Q2']['nodes'], f['Q2']['values'])
    d = {}
    for name in wells:
        coeff = data['layer1_deficit_models'][name]
        if not coeff:
            continue
        d[name] = m.var('deficit_' + name)
        row = {d[name]: 1}
        if 'own' in coeff:
            row[q[name]] = row.get(q[name], 0) - coeff['own']/20
        if 'Q' in coeff:
            row[Q] = -coeff['Q']
        if 'own2' in coeff:
            row[own2] = -coeff['own2']
        if 'Q2' in coeff:
            row[Q2] = -coeff['Q2']
        rhs = coeff.get('intercept', 0) - coeff.get('own', 0)*4
        m.row('deficit_definition_' + name, row, rhs, rhs)
    r = {}
    for name in wells:
        qlo, qhi = [data['decision_variables']['fixed'][name]]*2 if name in data['decision_variables']['fixed'] else domains[name]
        r[name] = m.var('r_' + name, 0, qhi)
        if name not in d:
            m.row('realized_no_deficit_' + name, {r[name]: 1, q[name]: -1}, 0, 0)
            continue
        L, U = data['deficit_bounds'][name]
        # Outward rounding protects Big-M values from decimal serialization of the supplied bounds.
        L -= 1e-6; U += 1e-6
        c = m.var('clipped_' + name, 0, qhi)
        b0, b1, b2 = [m.var(f'clip_{name}_branch_{j}', 0, 1, True) for j in range(3)]
        m.row('clip_' + name + '_one_branch', {b0: 1, b1: 1, b2: 1}, 1, 1)
        m.row('clip_' + name + '_nonpositive', {d[name]: 1, b0: U}, ub=U)
        m.row('clip_' + name + '_positive', {d[name]: 1, b0: -L}, lb=0)
        M = qhi - L
        m.row('clip_' + name + '_above_q', {d[name]: 1, q[name]: -1, b2: L-qhi}, lb=L-qhi)
        m.row('clip_' + name + '_zero', {c: 1, b0: qhi}, ub=qhi)
        m.row('clip_' + name + '_middle_low', {c: 1, d[name]: -1, b1: -M}, lb=-M)
        m.row('clip_' + name + '_middle_high', {c: 1, d[name]: -1, b1: M}, ub=M)
        m.row('clip_' + name + '_upper_low', {c: 1, q[name]: -1, b2: -qhi}, lb=-qhi)
        m.row('clip_' + name + '_upper_high', {c: 1, q[name]: -1, b2: qhi}, ub=qhi)
        m.row('clip_' + name + '_clipped_at_q', {c: 1, q[name]: -1}, ub=0)
        m.row('realized_' + name, {r[name]: 1, q[name]: -1, c: 1}, 0, 0)
    R = m.var('R')
    m.row('R_definition', {R: 1, **{i: -1 for i in r.values()}}, 0, 0)
    Z = m.var('Z')
    m.row('Z_definition', {Z: 20, R: -1}, -600, -600)
    Z2 = pwl(m, 'Z2', Z, f['Z2']['nodes'], f['Z2']['values'])
    fw = data['layer2']['FWIT']['coefficients']
    F = data['layer2']['FOPT']['coefficients']
    FWIT = m.var('FWIT')
    m.row('FWIT_definition', {FWIT: 1, Z: -fw['Z']}, fw['intercept'], fw['intercept'])
    m.row('epsilon_FWIT', {FWIT: 1}, ub=epsilon)
    FOPT = m.var('FOPT')
    frow = {FOPT: 1, Z2: -F['Z2']}
    for j, name in enumerate(wells, 1):
        frow[r[name]] = -F['r'+str(j)]/20
    rhs = F['intercept'] - sum(F['r'+str(j)]*4 for j in range(1, 9))
    m.row('FOPT_definition', frow, rhs, rhs)
    m.objective[FOPT] = -1
    ext = data['experimental_extension']
    regimes = {}
    threshold = ext['regime_threshold']
    for name in ext['wells']:
        lo, hi = domains[name]
        y = m.var('regime_' + name, 0, 1, True)
        regimes[name] = y
        m.row('regime_upper_' + name, {q[name]: 1, y: -(hi-threshold)}, ub=threshold)
        m.row('regime_lower_' + name, {q[name]: 1, y: -(threshold-lo)}, lb=lo)
    m.row('experimental_group_capacity', {q[name]: 1 for name in ext['wells']}, ub=ext['group_capacity'])
    m.row('experimental_max_high', {y: 1 for y in regimes.values()}, ub=ext['max_high_regimes'])
    return m, dict(q=q, r=r, R=R, FOPT=FOPT, FWIT=FWIT, regimes=regimes)


def interpolate(x, f):
    nodes, vals = f['nodes'], f['values']
    if x < nodes[0]-1e-7 or x > nodes[-1]+1e-7:
        raise ValueError('PWL argument outside public nodes')
    for j in range(len(nodes)-1):
        if x <= nodes[j+1]+1e-7:
            t = (x-nodes[j])/(nodes[j+1]-nodes[j])
            return vals[j]+t*(vals[j+1]-vals[j])
    raise AssertionError


def evaluate(data, requested):
    wells = data['wells']; f = data['pwl_functions']; l1 = data['layer1_deficit_models']
    Q = (sum(requested.values())-600)/20
    Q2 = interpolate(Q, f['Q2'])
    realized = {}
    for name in wells:
        co = l1[name]
        own = (requested[name]-80)/20
        deficit = co.get('intercept', 0) + co.get('own', 0)*own + co.get('Q', 0)*Q
        if 'own2' in co:
            deficit += co['own2']*interpolate(own, f['own2_INJECT3'])
        deficit += co.get('Q2', 0)*Q2
        realized[name] = requested[name] - min(max(deficit, 0), requested[name])
    R = sum(realized.values())
    Z = (R-600)/20
    F = data['layer2']['FOPT']['coefficients']
    FOPT = F['intercept'] + sum(F['r'+str(j)]*(realized[name]-80)/20 for j, name in enumerate(wells, 1)) + F['Z2']*interpolate(Z, f['Z2'])
    fw = data['layer2']['FWIT']['coefficients']
    FWIT = fw['intercept'] + fw['Z']*Z
    return dict(realized=realized, R=R, FOPT=FOPT, FWIT=FWIT)


def run(epsilon, data):
    m, ix = build(data, epsilon)
    result = m.solve()
    status = {0: 'optimal', 1: 'limit_reached', 2: 'infeasible', 3: 'unbounded', 4: 'solver_error'}.get(result.status, 'solver_error')
    out = dict(status=status, epsilon_FWIT=epsilon, requested=None, realized=None, R=None, FOPT=None, FWIT=None,
               solver_gap=float(result.mip_gap) if getattr(result, 'mip_gap', None) is not None else None,
               regimes=None)
    if result.x is not None:
        x = result.x
        requested = {name: float(x[i]) for name, i in ix['q'].items()}
        ev = evaluate(data, requested)
        for name, i in ix['r'].items():
            if abs(x[i]-ev['realized'][name]) > 2e-5:
                raise RuntimeError('realized verification failed for '+name)
        for field in ('R', 'FOPT', 'FWIT'):
            if abs(x[ix[field]]-ev[field]) > 2e-4:
                raise RuntimeError(field+' verification failed')
        if ev['FWIT'] > epsilon + 2e-5:
            raise RuntimeError('epsilon verification failed')
        out.update(requested=requested, **ev, regimes={name: int(round(x[i])) for name, i in ix['regimes'].items()})
    return out, m


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--epsilon', type=float, required=True)
    p.add_argument('--output', required=True, type=Path)
    args = p.parse_args()
    if not math.isfinite(args.epsilon):
        p.error('--epsilon must be finite')
    data = json.loads(SOURCE.read_text())
    result, _ = run(args.epsilon, data)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps(result, allow_nan=False))


if __name__ == '__main__':
    main()
