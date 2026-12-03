#!/usr/bin/env python3
"""Exact MILP for the public P2 piecewise-linear surrogate."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

ROOT = Path(__file__).resolve().parent
PROBLEM = ROOT / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer = [], [], [], []
        self.rows, self.lower, self.upper = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lo)
        self.ub.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({i: v for i, v in terms.items() if v})
        self.lower.append(lo)
        self.upper.append(hi)

    def solve(self, objective):
        rr, cc, vv = [], [], []
        for k, row in enumerate(self.rows):
            for i, v in row.items():
                rr.append(k); cc.append(i); vv.append(v)
        a = coo_array((np.asarray(vv, dtype=float),
                       (np.asarray(rr, dtype=np.int32), np.asarray(cc, dtype=np.int32))),
                      shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for i, v in objective.items():
            c[i] = v
        return milp(c, integrality=np.asarray(self.integer, dtype=np.int32),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(a, self.lower, self.upper),
                    options={'mip_rel_gap': 1e-9})


def pwl(m, label, arg, data):
    """Disaggregated interval graph: one active segment, local distance t."""
    xs, ys = data['nodes'], data['values']
    assert len(xs) == len(ys) and len(xs) >= 2
    assert all(b > a for a, b in zip(xs, xs[1:]))
    value = m.var(label)
    seg = [m.var(f'{label}_segment_{j}', binary=True) for j in range(len(xs)-1)]
    t = [m.var(f'{label}_distance_{j}', lo=0) for j in range(len(seg))]
    m.row({b: 1 for b in seg}, lo=1, hi=1)
    for j, (b, distance) in enumerate(zip(seg, t)):
        m.row({distance: 1, b: -(xs[j+1]-xs[j])}, hi=0)
    xrow = {arg: 1}
    yrow = {value: 1}
    for j, (b, distance) in enumerate(zip(seg, t)):
        xrow[b] = -xs[j]; xrow[distance] = -1
        yrow[b] = -ys[j]
        yrow[distance] = -(ys[j+1]-ys[j])/(xs[j+1]-xs[j])
    m.row(xrow, lo=0, hi=0)
    m.row(yrow, lo=0, hi=0)
    return value


def build(p, epsilon):
    m = Model()
    wells = p['wells']
    fixed = p['decision_variables']['fixed']
    domains = p['decision_variables']['domains']
    q = {}
    for w in wells:
        lo, hi = (fixed[w], fixed[w]) if w in fixed else domains[w]
        q[w] = m.var(f'q_{w}', lo, hi)
    m.row({q[w]: 1 for w in wells}, hi=p['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.row({Q: 20, **{q[w]: -1 for w in wells}}, lo=-600, hi=-600)
    own3 = m.var('own_INJECT3')
    m.row({own3: 20, q['INJECT3']: -1}, lo=-80, hi=-80)
    own2 = pwl(m, 'PWL_own2_INJECT3', own3, p['pwl_functions']['own2_INJECT3'])
    Q2 = pwl(m, 'PWL_Q2', Q, p['pwl_functions']['Q2'])
    r = {}
    for w in wells:
        spec = p['layer1_deficit_models'][w]
        if not spec:
            r[w] = q[w]
            continue
        d = m.var(f'deficit_{w}')
        equation = {d: 1, Q: -spec.get('Q', 0)}
        rhs = spec.get('intercept', 0) - 4 * spec.get('own', 0)
        if spec.get('own'):
            equation[q[w]] = -spec['own']/20
        if w == 'INJECT3':
            equation[own2] = -spec['own2']
            equation[Q2] = -spec['Q2']
        m.row(equation, lo=rhs, hi=rhs)
        L, U = p['deficit_bounds'][w]
        lo_q = fixed[w] if w in fixed else domains[w][0]
        if U >= lo_q:
            raise ValueError(f'public bounds do not establish deficit < q for {w}')
        if L > 0 or U < 0:
            raise ValueError(f'unexpected clipping bounds for {w}')
        clipped = m.var(f'clipped_{w}', lo=0)
        active = m.var(f'deficit_positive_{w}', binary=True)
        m.row({d: 1, clipped: -1}, hi=0)       # clipped >= d
        m.row({clipped: 1, active: -U}, hi=0)   # clipped <= U*y
        m.row({clipped: 1, d: -1, active: -L}, hi=-L)  # clipped <= d-L*(1-y)
        r[w] = m.var(f'r_{w}', lo=0)
        m.row({r[w]: 1, q[w]: -1, clipped: 1}, lo=0, hi=0)
    Z = m.var('Z')
    m.row({Z: 20, **{r[w]: -1 for w in wells}}, lo=-600, hi=-600)
    Z2 = pwl(m, 'PWL_Z2', Z, p['pwl_functions']['Z2'])
    fw = p['layer2']['FWIT']['coefficients']
    m.row({Z: fw['Z']}, hi=epsilon-fw['intercept'])
    ext = p.get('experimental_extension')
    regimes = {}
    if ext:
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            lo, hi = domains[w]
            y = m.var(f'regime_{w}', binary=True)
            regimes[w] = y
            # q <= threshold + (hi-threshold)*y
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            # q >= lo + (threshold-lo)*y
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({regimes[w]: 1 for w in ext['wells']}, hi=ext['max_high_regimes'])
        m.row({q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])
    fc = p['layer2']['FOPT']['coefficients']
    objective = {r[w]: -fc[f'r{i}']/20 for i, w in enumerate(wells, 1)}
    objective[Z2] = -fc['Z2']
    return m, q, r, Z, Z2, regimes, objective


def interpolate(x, spec):
    xs, ys = spec['nodes'], spec['values']
    if x < xs[0]-1e-6 or x > xs[-1]+1e-6:
        raise ValueError('argument outside public PWL nodes')
    for j in range(len(xs)-1):
        if x <= xs[j+1]:
            return ys[j] + (ys[j+1]-ys[j])*(x-xs[j])/(xs[j+1]-xs[j])
    return ys[-1]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    p = json.loads(PROBLEM.read_text())
    m, q, r, Z, Z2, regimes, objective = build(p, args.epsilon)
    result = m.solve(objective)
    if result.x is None:
        output = {'status': 'infeasible' if result.status == 2 else 'error',
                  'epsilon_FWIT': args.epsilon, 'requested': {}, 'realized': {},
                  'R': None, 'FOPT': None, 'FWIT': None, 'solver_gap': None,
                  'solver_message': result.message}
        if regimes:
            output['regimes'] = {}
    else:
        x = result.x
        requested = {w: float(x[q[w]]) for w in p['wells']}
        realized = {w: float(x[r[w]]) for w in p['wells']}
        R = sum(realized.values())
        z = (R-600)/20
        fc = p['layer2']['FOPT']['coefficients']
        FOPT = fc['intercept'] + sum(fc[f'r{i}']*(realized[w]-80)/20
                                      for i, w in enumerate(p['wells'], 1))
        FOPT += fc['Z2']*interpolate(z, p['pwl_functions']['Z2'])
        fw = p['layer2']['FWIT']['coefficients']
        FWIT = fw['intercept'] + fw['Z']*z
        output = {'status': 'optimal' if result.status == 0 else 'limit',
                  'epsilon_FWIT': args.epsilon, 'requested': requested,
                  'realized': realized, 'R': R, 'FOPT': FOPT, 'FWIT': FWIT,
                  'solver_gap': float(result.mip_gap) if result.mip_gap is not None else None}
        if regimes:
            output['regimes'] = {w: int(round(x[i])) for w, i in regimes.items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + '\n')
    if result.status != 0:
        raise SystemExit(f'MILP status {result.status}: {result.message}')


if __name__ == '__main__':
    main()
