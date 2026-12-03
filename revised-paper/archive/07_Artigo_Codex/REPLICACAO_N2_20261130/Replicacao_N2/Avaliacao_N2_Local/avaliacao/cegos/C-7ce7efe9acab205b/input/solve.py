#!/usr/bin/env python3
"""Exact MILP encoding of the public P2 piecewise-linear optimization problem."""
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
        self.names, self.lower, self.upper, self.integrality = [], [], [], []
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        index = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integrality.append(1 if binary else 0)
        return index

    def row(self, coefficients, lo=-math.inf, hi=math.inf):
        self.rows.append(coefficients)
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def eq(self, coefficients, value=0.0):
        self.row(coefficients, value, value)

    def pwl(self, name, argument, data):
        """One selected segment and a continuous position within it: exact PWL graph."""
        xs, ys = data['nodes'], data['values']
        out = self.var(name)
        segments = []
        positions = []
        for j in range(len(xs) - 1):
            b = self.var(f'{name}.segment.{j}', binary=True)
            t = self.var(f'{name}.position.{j}', lo=0.0)
            self.row({t: 1.0, b: -1.0}, hi=0.0)
            segments.append(b)
            positions.append(t)
        self.eq({b: 1.0 for b in segments}, 1.0)
        xrow = {argument: 1.0}
        yrow = {out: 1.0}
        for j, (b, t) in enumerate(zip(segments, positions)):
            xrow[b] = -xs[j]
            xrow[t] = -(xs[j + 1] - xs[j])
            yrow[b] = -ys[j]
            yrow[t] = -(ys[j + 1] - ys[j])
        self.eq(xrow)
        self.eq(yrow)
        return out

    def clipping(self, name, deficit, requested, bounds):
        """clip(d,0,q) = max(d,0) here because valid Dmax < every q minimum."""
        dmin, dmax = bounds
        if dmax < 0:
            raise ValueError(f'Invalid public deficit bound for {name}')
        clipped = self.var(f'clip.{name}', lo=0.0)
        if dmin >= 0:
            self.eq({clipped: 1.0, deficit: -1.0})
            return clipped
        active = self.var(f'clip_positive.{name}', binary=True)
        # clipped = max(deficit,0), using the supplied interval only as Big-M.
        self.row({clipped: 1.0, deficit: -1.0}, lo=0.0)
        self.row({clipped: 1.0}, lo=0.0)
        self.row({clipped: 1.0, active: -dmax}, hi=0.0)
        self.row({clipped: 1.0, deficit: -1.0, active: -dmin}, hi=-dmin)
        return clipped

    def solve(self, objective):
        ri, ci, vv = [], [], []
        for j, row in enumerate(self.rows):
            for i, val in row.items():
                if val:
                    ri.append(j); ci.append(i); vv.append(val)
        matrix = coo_matrix((vv, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        costs = np.zeros(len(self.names))
        costs[objective] = -1.0
        result = milp(costs, integrality=np.array(self.integrality),
                      bounds=Bounds(self.lower, self.upper),
                      constraints=LinearConstraint(matrix, self.row_lower, self.row_upper),
                      options={'mip_rel_gap': 1e-9, 'time_limit': 110})
        return result


def build(problem, epsilon):
    m = Model()
    wells = problem['wells']
    dv = problem['decision_variables']
    q = {}
    for w in wells:
        if w in dv['fixed']:
            v = dv['fixed'][w]
            q[w] = m.var(f'q.{w}', lo=v, hi=v)
        else:
            lo, hi = dv['domains'][w]
            q[w] = m.var(f'q.{w}', lo=lo, hi=hi)
    m.row({v: 1.0 for v in q.values()}, hi=dv['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20.0, **{v: -1.0 for v in q.values()}}, -600.0)
    pwls = problem['pwl_functions']
    Q2 = m.pwl('PWL.Q2', Q, pwls['Q2'])
    own3 = m.var('own.INJECT3')
    m.eq({own3: 20.0, q['INJECT3']: -1.0}, -80.0)
    own2 = m.pwl('PWL.own2_INJECT3', own3, pwls['own2_INJECT3'])
    r = {}
    for w in wells:
        coefficients = problem['layer1_deficit_models'][w]
        deficit = m.var(f'deficit.{w}')
        own = m.var(f'own.{w}') if w != 'INJECT3' else own3
        if w != 'INJECT3':
            m.eq({own: 20.0, q[w]: -1.0}, -80.0)
        row = {deficit: 1.0, own: -coefficients.get('own', 0.0),
               Q: -coefficients.get('Q', 0.0)}
        if w == 'INJECT3':
            row[own2] = -coefficients['own2']
            row[Q2] = -coefficients['Q2']
        m.eq(row, coefficients.get('intercept', 0.0))
        qmin = dv['fixed'].get(w, dv['domains'].get(w, [math.inf])[0])
        dmax = problem['deficit_bounds'][w][1]
        if dmax >= qmin:
            raise ValueError(f'Cannot simplify upper clip for {w}: bound {dmax} >= q minimum {qmin}')
        clip = m.clipping(w, deficit, q[w], problem['deficit_bounds'][w])
        r[w] = m.var(f'r.{w}')
        m.eq({r[w]: 1.0, q[w]: -1.0, clip: 1.0})
    R = m.var('R')
    m.eq({R: 1.0, **{v: -1.0 for v in r.values()}})
    Z = m.var('Z')
    m.eq({Z: 20.0, R: -1.0}, -600.0)
    Z2 = m.pwl('PWL.Z2', Z, pwls['Z2'])
    FOPT = m.var('FOPT')
    fc = problem['layer2']['FOPT']['coefficients']
    frow = {FOPT: 1.0, Z2: -fc['Z2']}
    for i, w in enumerate(wells, 1):
        frow[r[w]] = -fc[f'r{i}'] / 20.0
    m.eq(frow, fc['intercept'] - sum(fc[f'r{i}'] * 80.0 / 20.0 for i in range(1, len(wells) + 1)))
    FWIT = m.var('FWIT')
    wc = problem['layer2']['FWIT']['coefficients']
    m.eq({FWIT: 1.0, Z: -wc['Z']}, wc['intercept'])
    m.row({FWIT: 1.0}, hi=epsilon)
    regimes = {}
    if 'experimental_extension' in problem:
        ext = problem['experimental_extension']
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            lo, hi = dv['domains'][w]
            y = m.var(f'regime.{w}', binary=True)
            regimes[w] = y
            # y=0 => q<=threshold; y=1 => q>=threshold; equality allows either.
            m.row({q[w]: 1.0, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1.0, y: -(threshold-lo)}, lo=lo)
        m.row({y: 1.0 for y in regimes.values()}, hi=ext['max_high_regimes'])
        m.row({q[w]: 1.0 for w in ext['wells']}, hi=ext['group_capacity'])
    return m, {'q': q, 'r': r, 'R': R, 'FOPT': FOPT, 'FWIT': FWIT, 'regimes': regimes}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', required=True, type=float)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    problem = json.loads(PUBLIC.read_text())
    model, fields = build(problem, args.epsilon)
    result = model.solve(fields['FOPT'])
    if result.x is None:
        status = 'infeasible' if result.status == 2 else 'solver_error'
        output = {
            'status': status, 'epsilon_FWIT': args.epsilon,
            'requested': None, 'realized': None, 'R': None,
            'FOPT': None, 'FWIT': None, 'solver_gap': None,
            'message': str(result.message),
        }
        if fields['regimes']:
            output['regimes'] = None
        args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + '\n')
        return
    if result.status != 0:
        raise RuntimeError(f'MILP did not reach optimality: status={result.status}, message={result.message}')
    x = result.x
    output = {
        'status': 'optimal',
        'epsilon_FWIT': args.epsilon,
        'requested': {w: float(x[i]) for w, i in fields['q'].items()},
        'realized': {w: float(x[i]) for w, i in fields['r'].items()},
        'R': float(x[fields['R']]),
        'FOPT': float(x[fields['FOPT']]),
        'FWIT': float(x[fields['FWIT']]),
        'solver_gap': float(result.mip_gap),
    }
    if fields['regimes']:
        output['regimes'] = {w: int(round(x[i])) for w, i in fields['regimes'].items()}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
