#!/usr/bin/env python3
"""Exact MILP representation of the public P2 v3 mathematical problem."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

SOURCE = Path(__file__).resolve().parent / 'shared' / 'problema_p2_public.json'


class MILP:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.row_lb, self.row_ub = [], [], []

    def var(self, name, lb=-np.inf, ub=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lb)
        self.ub.append(1.0 if binary else ub)
        self.integrality.append(1 if binary else 0)
        return k

    def row(self, terms, lb=-np.inf, ub=np.inf):
        self.rows.append(terms)
        self.row_lb.append(lb)
        self.row_ub.append(ub)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def le(self, terms, rhs):
        self.row(terms, ub=rhs)

    def ge(self, terms, rhs):
        self.row(terms, lb=rhs)

    def solve(self, objective):
        ii, jj, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                if value:
                    ii.append(i); jj.append(j); vv.append(value)
        matrix = coo_matrix((vv, (ii, jj)), shape=(len(self.rows), len(self.names))).tocsr()
        cost = np.zeros(len(self.names))
        for j, value in objective.items():
            cost[j] = -value
        result = milp(cost, integrality=np.array(self.integrality),
                      bounds=Bounds(self.lb, self.ub),
                      constraints=LinearConstraint(matrix, self.row_lb, self.row_ub),
                      options={'mip_rel_gap': 1e-10})
        return result


def pwl(m, label, x, data):
    """One active segment; t_s is its unscaled interpolation fraction."""
    nodes, values = data['nodes'], data['values']
    assert len(nodes) == len(values) and len(nodes) >= 2
    assert all(nodes[i+1] > nodes[i] for i in range(len(nodes)-1))
    value = m.var('pwl_' + label)
    active = [m.var(f'{label}_segment_{s}', binary=True) for s in range(len(nodes)-1)]
    t = [m.var(f'{label}_fraction_{s}', lb=0) for s in range(len(nodes)-1)]
    m.eq({s: 1 for s in active}, 1)
    for a, f in zip(active, t):
        m.le({f: 1, a: -1}, 0)
    xrow = {x: 1}
    vrow = {value: 1}
    for s, (a, f) in enumerate(zip(active, t)):
        xrow[a] = -nodes[s]
        xrow[f] = -(nodes[s+1]-nodes[s])
        vrow[a] = -values[s]
        vrow[f] = -(values[s+1]-values[s])
    m.eq(xrow, 0)
    m.eq(vrow, 0)
    return value


def build_and_solve(data, epsilon):
    m = MILP()
    wells = data['wells']
    domains = data['decision_variables']['domains']
    q = {}
    for well in wells:
        if well in data['decision_variables']['fixed']:
            v = data['decision_variables']['fixed'][well]
            q[well] = m.var('q_'+well, v, v)
        else:
            q[well] = m.var('q_'+well, *domains[well])
    m.le({v: 1 for v in q.values()}, data['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own3 = m.var('own_INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    p_own = pwl(m, 'own2_INJECT3', own3, data['pwl_functions']['own2_INJECT3'])
    p_Q = pwl(m, 'Q2', Q, data['pwl_functions']['Q2'])

    deficit, clipped, r = {}, {}, {}
    for well in wells:
        coeff = data['layer1_deficit_models'][well]
        d = m.var('deficit_'+well)
        deficit[well] = d
        row = {d: 1}
        rhs = coeff.get('intercept', 0)
        if 'Q' in coeff: row[Q] = -coeff['Q']
        if 'Q2' in coeff: row[p_Q] = -coeff['Q2']
        if 'own' in coeff:
            row[q[well]] = -coeff['own']/20
            rhs -= 4*coeff['own']
        if 'own2' in coeff: row[p_own] = -coeff['own2']
        m.eq(row, rhs)
        c = m.var('clipped_'+well, lb=0)
        clipped[well] = c
        L, U = data['deficit_bounds'][well]
        # Public bounds are constants for Big-M only, never feasibility bounds on d.
        if L == U == 0:
            m.eq({c: 1}, 0)
        else:
            b = m.var('positive_deficit_'+well, binary=True)
            m.ge({c: 1, d: -1}, 0)
            m.le({c: 1, d: -1, b: -L}, -L)
            m.le({c: 1, b: -U}, 0)
        r[well] = m.var('r_'+well)
        m.eq({r[well]: 1, q[well]: -1, c: 1}, 0)

    R = m.var('R')
    m.eq({R: 1, **{v: -1 for v in r.values()}}, 0)
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    p_Z = pwl(m, 'Z2', Z, data['pwl_functions']['Z2'])
    fopt_coeff = data['layer2']['FOPT']['coefficients']
    fopt_const = fopt_coeff['intercept'] - 4*sum(fopt_coeff['r'+str(i)] for i in range(1, 9))
    objective = {r[w]: fopt_coeff['r'+str(i)]/20 for i, w in enumerate(wells, 1)}
    objective[p_Z] = fopt_coeff['Z2']
    fwit_coeff = data['layer2']['FWIT']['coefficients']
    FWIT = m.var('FWIT')
    m.eq({FWIT: 1, Z: -fwit_coeff['Z']}, fwit_coeff['intercept'])
    m.le({FWIT: 1}, epsilon)

    regimes = {}
    extension = data.get('experimental_extension')
    if extension:
        threshold = extension['regime_threshold']
        for well in extension['wells']:
            lo, hi = domains[well]
            y = m.var('regime_'+well, binary=True)
            regimes[well] = y
            m.le({q[well]: 1, y: -(hi-threshold)}, threshold)
            m.ge({q[well]: 1, y: -(threshold-lo)}, lo)
        m.le({v: 1 for v in regimes.values()}, extension['max_high_regimes'])
        m.le({q[w]: 1 for w in extension['wells']}, extension['group_capacity'])

    result = m.solve(objective)
    status_map = {0: 'optimal', 1: 'limit', 2: 'infeasible', 3: 'unbounded', 4: 'solver_error'}
    out = {'status': status_map.get(result.status, 'solver_error'), 'epsilon_FWIT': epsilon,
           'requested': None, 'realized': None, 'R': None, 'FOPT': None,
           'FWIT': None, 'solver_gap': None}
    if regimes:
        out['regimes'] = None
    if result.x is not None:
        x = result.x
        out['requested'] = {w: float(x[v]) for w, v in q.items()}
        out['realized'] = {w: float(x[v]) for w, v in r.items()}
        out['R'] = float(x[R])
        out['FOPT'] = float(fopt_const + sum(x[j]*coef for j, coef in objective.items()))
        out['FWIT'] = float(x[FWIT])
        gap = getattr(result, 'mip_gap', None)
        out['solver_gap'] = float(gap) if gap is not None and math.isfinite(gap) else None
        if regimes:
            out['regimes'] = {w: int(round(x[v])) for w, v in regimes.items()}
    return out, result, m


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        out = {'status': 'error', 'epsilon_FWIT': None, 'requested': None,
               'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
               'solver_gap': None, 'regimes': None,
               'error': '--epsilon must be finite'}
        Path(args.output).write_text(json.dumps(out, indent=2) + '\n')
        return
    with SOURCE.open() as f:
        data = json.load(f)
    try:
        out, result, _ = build_and_solve(data, args.epsilon)
    except Exception as exc:
        out = {'status': 'error', 'epsilon_FWIT': args.epsilon, 'requested': None,
               'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
               'solver_gap': None, 'error': str(exc)}
        if data.get('experimental_extension'):
            out['regimes'] = None
    Path(args.output).write_text(json.dumps(out, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
