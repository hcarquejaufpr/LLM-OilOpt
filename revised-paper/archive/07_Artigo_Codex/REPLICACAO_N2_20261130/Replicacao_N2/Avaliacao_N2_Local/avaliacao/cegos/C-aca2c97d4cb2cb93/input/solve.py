#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 problem."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "shared" / "problema_p2_public.json"


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(int(binary))
        return k

    def row(self, coefficients, lo=-np.inf, hi=np.inf):
        self.rows.append({k: float(v) for k, v in coefficients.items() if v != 0})
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def eq(self, coefficients, value):
        self.row(coefficients, value, value)

    def solve(self, objective):
        ri, ci, data = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                ri.append(i); ci.append(j); data.append(v)
        A = coo_matrix((data, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1
        return milp(c, integrality=np.asarray(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(A, self.row_lower, self.row_upper),
                    options={"mip_rel_gap": 1e-10})


def pwl(m, label, argument, spec):
    """One active segment, with its local interpolation coordinate in [0,1]."""
    xs, ys = spec['nodes'], spec['values']
    assert len(xs) == len(ys) and all(b > a for a, b in zip(xs, xs[1:]))
    result = m.var(label)
    active = [m.var(f'{label}.segment.{j}', binary=True) for j in range(len(xs)-1)]
    theta = [m.var(f'{label}.theta.{j}', lo=0, hi=1) for j in range(len(xs)-1)]
    m.eq({k: 1 for k in active}, 1)
    for b, t in zip(active, theta):
        m.row({t: 1, b: -1}, hi=0)
    xrow = {argument: 1}
    yrow = {result: 1}
    for j, (b, t) in enumerate(zip(active, theta)):
        xrow[b] = -xs[j]
        xrow[t] = -(xs[j+1]-xs[j])
        yrow[b] = -ys[j]
        yrow[t] = -(ys[j+1]-ys[j])
    m.eq(xrow, 0)
    m.eq(yrow, 0)
    return result


def construct(p, epsilon):
    m = Model()
    wells = p['wells']
    dv = p['decision_variables']
    q = {}
    for w in wells:
        if w in dv['fixed']:
            v = dv['fixed'][w]
            q[w] = m.var(f'q.{w}', lo=v, hi=v)
        else:
            lo, hi = dv['domains'][w]
            q[w] = m.var(f'q.{w}', lo=lo, hi=hi)
    m.row({i: 1 for i in q.values()}, hi=dv['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{i: -1 for i in q.values()}}, -600)
    own3 = m.var('own.INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    own2 = pwl(m, 'PWL.own2_INJECT3', own3, p['pwl_functions']['own2_INJECT3'])
    Q2 = pwl(m, 'PWL.Q2', Q, p['pwl_functions']['Q2'])

    r = {}
    for w in wells:
        if not p['layer1_deficit_models'][w]:
            r[w] = m.var(f'r.{w}')
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        terms = p['layer1_deficit_models'][w]
        d = m.var(f'deficit.{w}')
        dr = {d: 1, Q: -terms.get('Q', 0), q[w]: -terms.get('own', 0)/20}
        constant = terms.get('intercept', 0) - 4*terms.get('own', 0)
        if w == 'INJECT3':
            dr[own2] = -terms['own2']
            dr[Q2] = -terms['Q2']
        m.eq(dr, constant)
        # Public deficit bounds validate the disjunction constants; they are
        # not independent constraints on the deficit variable.
        L, U = p['deficit_bounds'][w]
        qlo = dv['fixed'].get(w, dv['domains'].get(w, [None])[0])
        if not (L <= 0 <= U and U < qlo):
            raise ValueError(f'Invalid clipping constants for {w}')
        c = m.var(f'clipped_deficit.{w}', lo=0)
        positive = m.var(f'positive_deficit.{w}', binary=True)
        # c = max(0,d); d <= U < q for all public feasible requested rates.
        m.row({c: 1, d: -1}, lo=0)
        m.row({c: 1, positive: -U}, hi=0)
        m.row({c: 1, d: -1, positive: -L}, hi=-L)
        r[w] = m.var(f'r.{w}')
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)

    ext = p.get('experimental_extension')
    regimes = {}
    if ext:
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            lo, hi = dv['domains'][w]
            y = m.var(f'regime.{w}', binary=True)
            regimes[w] = y
            # y=0 => q<=threshold; y=1 => q>=threshold.
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({y: 1 for y in regimes.values()}, hi=ext['max_high_regimes'])
        m.row({q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])

    R = m.var('R')
    m.eq({R: 1, **{i: -1 for i in r.values()}}, 0)
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = pwl(m, 'PWL.Z2', Z, p['pwl_functions']['Z2'])
    fc = p['layer2']['FOPT']['coefficients']
    FOPT = m.var('FOPT')
    frow = {FOPT: 1, Z2: -fc['Z2']}
    for j, w in enumerate(wells, 1):
        frow[r[w]] = -fc[f'r{j}']/20
    m.eq(frow, fc['intercept'] - 4*sum(fc[f'r{j}'] for j in range(1,len(wells)+1)))
    wc = p['layer2']['FWIT']['coefficients']
    FWIT = m.var('FWIT')
    m.eq({FWIT: 1, Z: -wc['Z']}, wc['intercept'])
    m.row({FWIT: 1}, hi=epsilon)
    return m, q, r, regimes, R, FOPT, FWIT


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('--epsilon must be finite')
    p = json.loads(PUBLIC.read_text())
    m, q, r, regimes, R, FOPT, FWIT = construct(p, args.epsilon)
    result = m.solve(FOPT)
    if result.x is None or result.status != 0:
        output = {'status': 'infeasible' if result.status == 2 else 'error',
                  'epsilon_FWIT': args.epsilon, 'solver_message': str(result.message)}
    else:
        x = result.x
        output = {'status': 'optimal', 'epsilon_FWIT': args.epsilon,
                  'requested': {w: float(x[k]) for w,k in q.items()},
                  'realized': {w: float(x[k]) for w,k in r.items()},
                  'R': float(x[R]), 'FOPT': float(x[FOPT]),
                  'FWIT': float(x[FWIT]), 'solver_gap': float(result.mip_gap)}
        if regimes:
            output['regimes'] = {w: int(round(x[k])) for w,k in regimes.items()}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + '\n')
    if output['status'] != 'optimal':
        raise SystemExit(2)


if __name__ == '__main__':
    main()
