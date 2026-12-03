#!/usr/bin/env python3
"""Exact MILP for the public P2 problem (SciPy/HiGHS)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer, self.obj = [], [], [], [], []
        self.rows, self.lhs, self.rhs = [], [], []

    def var(self, name, lb=-np.inf, ub=np.inf, binary=False, obj=0.0):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lb)
        self.ub.append(1.0 if binary else ub)
        self.integer.append(1 if binary else 0)
        self.obj.append(obj)
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({i: v for i, v in terms.items() if v != 0})
        self.lhs.append(lo)
        self.rhs.append(hi)

    def eq(self, terms, value):
        self.row(terms, value, value)

    def pwl(self, name, argument, definition):
        """Disaggregated convex combination on exactly one public segment."""
        xs, ys = definition['nodes'], definition['values']
        assert len(xs) == len(ys) and len(xs) > 1
        assert all(xs[j] < xs[j + 1] for j in range(len(xs) - 1))
        value = self.var(name)
        segments = [self.var(f'{name}.segment{j}', binary=True) for j in range(len(xs) - 1)]
        fractions = [self.var(f'{name}.fraction{j}', lb=0) for j in range(len(xs) - 1)]
        self.eq({b: 1 for b in segments}, 1)
        for t, b in zip(fractions, segments):
            self.row({t: 1, b: -1}, hi=0)
        self.eq({argument: 1, **{b: -xs[j] for j, b in enumerate(segments)},
                 **{t: -(xs[j + 1] - xs[j]) for j, t in enumerate(fractions)}}, 0)
        self.eq({value: 1, **{b: -ys[j] for j, b in enumerate(segments)},
                 **{t: -(ys[j + 1] - ys[j]) for j, t in enumerate(fractions)}}, 0)
        return value

    def solve(self):
        ri, ci, values = [], [], []
        for row_number, row in enumerate(self.rows):
            for col, coefficient in row.items():
                ri.append(row_number)
                ci.append(col)
                values.append(coefficient)
        matrix = coo_matrix((values, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.asarray(self.obj), integrality=np.asarray(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(matrix, self.lhs, self.rhs),
                    options={'mip_rel_gap': 1e-9})


def add(terms, index, value):
    terms[index] = terms.get(index, 0.0) + value


def interpolate(x, definition):
    xs, ys = definition['nodes'], definition['values']
    if x < xs[0] - 1e-7 or x > xs[-1] + 1e-7:
        raise ValueError('PWL argument outside public nodes')
    for j in range(len(xs) - 1):
        if x <= xs[j + 1]:
            return ys[j] + (ys[j + 1] - ys[j]) * (x - xs[j]) / (xs[j + 1] - xs[j])
    return ys[-1]


def build(problem, epsilon):
    m = Model()
    wells = problem['wells']
    dv = problem['decision_variables']
    q = {}
    for well in wells:
        lo, hi = ([dv['fixed'][well]] * 2 if well in dv['fixed'] else dv['domains'][well])
        q[well] = m.var('q.' + well, lb=lo, ub=hi)
    m.row({q[w]: 1 for w in wells}, hi=dv['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own = m.var('own.INJECT3')
    m.eq({own: 20, q['INJECT3']: -1}, -80)
    pwl = problem['pwl_functions']
    own2 = m.pwl('PWL.own2_INJECT3', own, pwl['own2_INJECT3'])
    Q2 = m.pwl('PWL.Q2', Q, pwl['Q2'])
    r = {}
    for well in wells:
        r[well] = m.var('r.' + well)
        coef = problem['layer1_deficit_models'][well]
        d = m.var('deficit.' + well)
        expression = {d: 1}
        intercept = coef.get('intercept', 0.0) - 4 * coef.get('own', 0.0)
        add(expression, q[well], -coef.get('own', 0.0) / 20)
        add(expression, Q, -coef.get('Q', 0.0))
        if well == 'INJECT3':
            add(expression, own2, -coef['own2'])
            add(expression, Q2, -coef['Q2'])
        m.eq(expression, intercept)
        lower, upper = problem['deficit_bounds'][well]
        if lower == upper == 0:
            m.eq({r[well]: 1, q[well]: -1}, 0)
        else:
            positive = m.var('positive_deficit.' + well, lb=0)
            active = m.var('deficit_active.' + well, binary=True)
            # positive=max(d,0); bounds are used exclusively as Big-M constants.
            m.row({positive: 1, d: -1}, lo=0)
            m.row({positive: 1, active: -upper}, hi=0)
            m.row({positive: 1, d: -1, active: -lower}, hi=-lower)
            m.eq({r[well]: 1, q[well]: -1, positive: 1}, 0)
    R = m.var('R')
    m.eq({R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl('PWL.Z2', Z, pwl['Z2'])
    fw = problem['layer2']['FWIT']['coefficients']
    m.row({Z: fw['Z']}, hi=epsilon - fw['intercept'])
    fc = problem['layer2']['FOPT']['coefficients']
    for i, well in enumerate(wells, 1):
        m.obj[r[well]] = -fc[f'r{i}'] / 20
    m.obj[Z2] = -fc['Z2']
    regimes = {}
    if 'experimental_extension' in problem:
        ext = problem['experimental_extension']
        threshold = ext['regime_threshold']
        for well in ext['wells']:
            y = m.var('regime.' + well, binary=True)
            regimes[well] = y
            lo, hi = dv['domains'][well]
            m.row({q[well]: 1, y: -(hi - threshold)}, hi=threshold)
            m.row({q[well]: 1, y: -(threshold - lo)}, lo=lo)
        m.row({regimes[w]: 1 for w in ext['wells']}, hi=ext['max_high_regimes'])
        m.row({q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])
    return m, q, r, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    p = json.loads((ROOT / 'shared/problema_p2_public.json').read_text())
    m, q, r, regimes = build(p, args.epsilon)
    result = m.solve()
    if result.status != 0 or result.x is None:
        raise RuntimeError(f'MILP failed: status={result.status}; {result.message}')
    x = result.x
    requested = {w: float(x[i]) for w, i in q.items()}
    realized = {w: float(x[i]) for w, i in r.items()}
    # Report the public functions evaluated at the incumbent, avoiding solver row tolerances.
    total_q = sum(requested.values())
    Qvalue = (total_q - 600) / 20
    for w in p['wells']:
        c = p['layer1_deficit_models'][w]
        own_value = (requested[w] - 80) / 20
        deficit = c.get('intercept', 0) + c.get('own', 0) * own_value + c.get('Q', 0) * Qvalue
        if w == 'INJECT3':
            deficit += c['own2'] * interpolate(own_value, p['pwl_functions']['own2_INJECT3'])
            deficit += c['Q2'] * interpolate(Qvalue, p['pwl_functions']['Q2'])
        realized[w] = requested[w] - min(max(deficit, 0), requested[w])
    Rvalue = sum(realized.values())
    Zvalue = (Rvalue - 600) / 20
    fc = p['layer2']['FOPT']['coefficients']
    fopt = fc['intercept'] + sum(fc[f'r{i}'] * (realized[w] - 80) / 20
                                   for i, w in enumerate(p['wells'], 1))
    fopt += fc['Z2'] * interpolate(Zvalue, p['pwl_functions']['Z2'])
    fw = p['layer2']['FWIT']['coefficients']
    fwit = fw['intercept'] + fw['Z'] * Zvalue
    output = {'status': 'optimal', 'epsilon_FWIT': args.epsilon, 'requested': requested,
              'realized': realized, 'R': Rvalue, 'FOPT': fopt, 'FWIT': fwit,
              'solver_gap': float(result.mip_gap)}
    if regimes:
        output['regimes'] = {w: int(round(x[i])) for w, i in regimes.items()}
    args.output.write_text(json.dumps(output, indent=2) + '\n')


if __name__ == '__main__':
    main()
