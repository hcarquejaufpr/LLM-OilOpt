#!/usr/bin/env python3
"""Exact MILP for the public P2 model, using SciPy/HiGHS."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

SOURCE = Path(__file__).resolve().parent / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.lower, self.upper = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        k = len(self.names)
        self.names.append(name)
        self.lb.append(lo)
        self.ub.append(hi)
        self.integrality.append(1 if binary else 0)
        return k

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({k: v for k, v in terms.items() if v})
        self.lower.append(lo)
        self.upper.append(hi)

    def pwl(self, name, arg, nodes, values):
        """One selected segment and its continuous local coordinate."""
        segs = []
        out = self.var(name + '_value')
        for j in range(len(nodes)-1):
            z = self.var(f'{name}_segment_{j}', 0, 1, True)
            t = self.var(f'{name}_position_{j}', 0, 1)
            self.row({t: 1, z: -1}, hi=0)
            segs.append((z, t))
        self.row({z: 1 for z, _ in segs}, lo=1, hi=1)
        xrow, yrow = {arg: 1}, {out: 1}
        for j, (z, t) in enumerate(segs):
            xrow[z] = -nodes[j]
            xrow[t] = -(nodes[j+1]-nodes[j])
            yrow[z] = -values[j]
            yrow[t] = -(values[j+1]-values[j])
        self.row(xrow, lo=0, hi=0)
        self.row(yrow, lo=0, hi=0)
        return out

    def matrices(self):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                rr.append(i); cc.append(j); vv.append(value)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return Bounds(self.lb, self.ub), LinearConstraint(a, self.lower, self.upper)


def build(data, epsilon):
    m = Model()
    wells = data['wells']
    domains = data['decision_variables']['domains']
    q = {}
    for well in wells:
        if well in data['decision_variables']['fixed']:
            fixed = data['decision_variables']['fixed'][well]
            q[well] = m.var('q_' + well, fixed, fixed)
        else:
            lo, hi = domains[well]
            q[well] = m.var('q_' + well, lo, hi)
    m.row({v: 1 for v in q.values()}, hi=data['decision_variables']['capacity_requested'])

    extension = data.get('experimental_extension')
    regimes = {}
    if extension:
        threshold = extension['regime_threshold']
        for well in extension['wells']:
            lo, hi = domains[well]
            y = m.var('regime_' + well, 0, 1, True)
            regimes[well] = y
            # y=0: q<=threshold; y=1: q>=threshold. Equality admits both.
            m.row({q[well]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[well]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({v: 1 for v in regimes.values()}, hi=extension['max_high_regimes'])
        m.row({q[w]: 1 for w in extension['wells']}, hi=extension['group_capacity'])

    total_q = m.var('total_requested')
    m.row({total_q: 1, **{v: -1 for v in q.values()}}, lo=0, hi=0)
    Q = m.var('Q')
    m.row({Q: 20, total_q: -1}, lo=-600, hi=-600)
    pwls = data['pwl_functions']
    Q2 = m.pwl('Q2', Q, pwls['Q2']['nodes'], pwls['Q2']['values'])

    own = m.var('own_INJECT3')
    m.row({own: 20, q['INJECT3']: -1}, lo=-80, hi=-80)
    own2 = m.pwl('own2_INJECT3', own, pwls['own2_INJECT3']['nodes'], pwls['own2_INJECT3']['values'])

    r = {}
    deficit = {}
    for well in wells:
        spec = data['layer1_deficit_models'][well]
        r[well] = m.var('r_' + well)
        if not spec:
            m.row({r[well]: 1, q[well]: -1}, lo=0, hi=0)
            continue
        d = m.var('deficit_' + well)
        deficit[well] = d
        expr = {d: 1}
        if 'own' in spec:
            expr[own] = -spec['own']
        if 'Q' in spec:
            expr[Q] = -spec['Q']
        if 'own2' in spec:
            expr[own2] = -spec['own2']
        if 'Q2' in spec:
            expr[Q2] = -spec['Q2']
        m.row(expr, lo=spec.get('intercept', 0), hi=spec.get('intercept', 0))
        L, U = data['deficit_bounds'][well]
        qmin = data['decision_variables']['fixed'].get(well, domains.get(well, [None])[0])
        if not (L <= 0 <= U and U < qmin):
            raise ValueError(f'Cannot certify upper clip inactive for {well}')
        w = m.var('positive_deficit_' + well, 0)
        b = m.var('positive_branch_' + well, 0, 1, True)
        # w=max(d,0); bounds L,U occur only as M coefficients.
        m.row({w: 1, d: -1}, lo=0)
        m.row({w: 1, b: -U}, hi=0)
        m.row({w: 1, d: -1, b: -L}, hi=-L)
        m.row({r[well]: 1, q[well]: -1, w: 1}, lo=0, hi=0)

    R = m.var('R')
    m.row({R: 1, **{v: -1 for v in r.values()}}, lo=0, hi=0)
    Z = m.var('Z')
    m.row({Z: 20, R: -1}, lo=-600, hi=-600)
    Z2 = m.pwl('Z2', Z, pwls['Z2']['nodes'], pwls['Z2']['values'])
    fwit = data['layer2']['FWIT']['coefficients']
    m.row({Z: fwit['Z'] / 100000}, hi=(epsilon-fwit['intercept']) / 100000)
    fopt = data['layer2']['FOPT']['coefficients']
    c = np.zeros(len(m.names))
    for i, well in enumerate(wells, 1):
        c[r[well]] = -fopt['r' + str(i)] / 20 / 100000
    c[Z2] = -fopt['Z2'] / 100000
    return m, c, q, r, R, Z, Z2, regimes


def interpolate(x, nodes, values):
    if x < nodes[0]-1e-7 or x > nodes[-1]+1e-7:
        raise ValueError('PWL argument outside public node range')
    for j in range(len(nodes)-1):
        if x <= nodes[j+1]+1e-9:
            t = (x-nodes[j])/(nodes[j+1]-nodes[j])
            return values[j] + t*(values[j+1]-values[j])
    return values[-1]


def evaluate(data, requested):
    Q = (sum(requested.values())-600)/20
    p = data['pwl_functions']
    Q2 = interpolate(Q, p['Q2']['nodes'], p['Q2']['values'])
    own = (requested['INJECT3']-80)/20
    own2 = interpolate(own, p['own2_INJECT3']['nodes'], p['own2_INJECT3']['values'])
    realized = {}
    for well in data['wells']:
        s = data['layer1_deficit_models'][well]
        d = (s.get('intercept', 0) + s.get('own', 0)*own + s.get('Q', 0)*Q
             + s.get('own2', 0)*own2 + s.get('Q2', 0)*Q2)
        realized[well] = requested[well] - min(max(d, 0), requested[well])
    R = sum(realized.values())
    Z = (R-600)/20
    Z2 = interpolate(Z, p['Z2']['nodes'], p['Z2']['values'])
    fc = data['layer2']['FOPT']['coefficients']
    FOPT = fc['intercept'] + sum(fc['r'+str(i)]*(realized[w]-80)/20
                                    for i, w in enumerate(data['wells'], 1)) + fc['Z2']*Z2
    wc = data['layer2']['FWIT']['coefficients']
    FWIT = wc['intercept'] + wc['Z']*Z
    return realized, R, FOPT, FWIT


def solve(epsilon):
    data = json.loads(SOURCE.read_text())
    m, c, q, r, Rvar, Z, Z2, regimes = build(data, epsilon)
    bounds, constraints = m.matrices()
    result = milp(c, integrality=m.integrality, bounds=bounds,
                  constraints=constraints, options={'mip_rel_gap': 1e-9})
    labels = {0: 'optimal', 1: 'limit', 2: 'infeasible', 3: 'unbounded', 4: 'error'}
    output = {'status': labels.get(result.status, 'error'), 'epsilon_FWIT': epsilon,
              'requested': None, 'realized': None, 'R': None, 'FOPT': None,
              'FWIT': None, 'solver_gap': None}
    if result.x is not None:
        requested = {w: float(result.x[v]) for w, v in q.items()}
        realized, total, fopt, fwit = evaluate(data, requested)
        output.update(requested=requested, realized=realized, R=total,
                      FOPT=fopt, FWIT=fwit,
                      solver_gap=float(getattr(result, 'mip_gap', math.nan)))
        if regimes:
            output['regimes'] = {w: int(round(result.x[v])) for w, v in regimes.items()}
        if fwit > epsilon + 1e-4 or abs(total-result.x[Rvar]) > 1e-4:
            output['status'] = 'error'
            output['message'] = 'Independent evaluation differs from MILP feasibility'
    elif regimes:
        output['regimes'] = None
    if result.status != 0:
        output['message'] = str(result.message)
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    try:
        if not math.isfinite(args.epsilon):
            raise ValueError('epsilon must be finite')
        answer = solve(args.epsilon)
    except Exception as exc:
        answer = {'status': 'error', 'epsilon_FWIT': args.epsilon,
                  'requested': None, 'realized': None, 'R': None, 'FOPT': None,
                  'FWIT': None, 'solver_gap': None, 'regimes': None,
                  'message': f'{type(exc).__name__}: {exc}'}
    args.output.write_text(json.dumps(answer, indent=2, allow_nan=False) + '\n')
    print(json.dumps(answer, allow_nan=False))


if __name__ == '__main__':
    main()
