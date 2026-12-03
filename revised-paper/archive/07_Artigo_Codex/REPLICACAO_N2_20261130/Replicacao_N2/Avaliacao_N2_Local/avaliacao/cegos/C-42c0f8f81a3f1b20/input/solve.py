#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 problem, including its regime extension."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / 'shared' / 'problema_p2_public.json').read_text())
WELLS = DATA['wells']


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer, self.cost = [], [], [], [], []
        self.rows = []

    def var(self, name, low=-math.inf, high=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else low)
        self.ub.append(1 if binary else high)
        self.integer.append(1 if binary else 0)
        self.cost.append(0.)
        return i

    def row(self, terms, low=-math.inf, high=math.inf):
        combined = {}
        for k, v in terms.items():
            combined[k] = combined.get(k, 0.) + v
        self.rows.append((combined, low, high))

    def pwl(self, label, x, nodes, values):
        """Disaggregated, one-active-segment graph of linear interpolation."""
        assert len(nodes) == len(values) and len(nodes) >= 2
        assert all(b > a for a, b in zip(nodes, nodes[1:]))
        segments = len(nodes) - 1
        b = [self.var(f'{label}.segment.{j}', binary=True) for j in range(segments)]
        t = [self.var(f'{label}.fraction.{j}', low=0, high=1) for j in range(segments)]
        y = self.var(f'{label}.value')
        self.row({k: 1 for k in b}, low=1, high=1)
        for bj, tj in zip(b, t):
            self.row({tj: 1, bj: -1}, high=0)
        xrow = {x: 1}
        yrow = {y: 1}
        for j in range(segments):
            xrow[b[j]] = -nodes[j]
            xrow[t[j]] = -(nodes[j+1] - nodes[j])
            yrow[b[j]] = -values[j]
            yrow[t[j]] = -(values[j+1] - values[j])
        self.row(xrow, low=0, high=0)
        self.row(yrow, low=0, high=0)
        return y

    def solve(self):
        rr, cc, vv, lows, highs = [], [], [], [], []
        for i, (terms, lo, hi) in enumerate(self.rows):
            lows.append(lo)
            highs.append(hi)
            for j, value in terms.items():
                if value:
                    rr.append(i)
                    cc.append(j)
                    vv.append(value)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.array(self.cost), integrality=np.array(self.integer),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(matrix, lows, highs),
                    options={'mip_rel_gap': 1e-9})


def build(epsilon):
    m = Model()
    domains = DATA['decision_variables']['domains']
    q = {}
    for w in WELLS:
        if w in DATA['decision_variables']['fixed']:
            fixed = DATA['decision_variables']['fixed'][w]
            q[w] = m.var('q.' + w, fixed, fixed)
        else:
            q[w] = m.var('q.' + w, *domains[w])
    m.row({v: 1 for v in q.values()}, high=DATA['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.row({Q: 20, **{v: -1 for v in q.values()}}, low=-600, high=-600)
    own3 = m.var('own.INJECT3')
    m.row({own3: 20, q['INJECT3']: -1}, low=-80, high=-80)
    functions = DATA['pwl_functions']
    own2 = m.pwl('own2_INJECT3', own3, **{k: functions['own2_INJECT3'][k] for k in ('nodes', 'values')})
    Q2 = m.pwl('Q2', Q, **{k: functions['Q2'][k] for k in ('nodes', 'values')})
    r = {}
    for w in WELLS:
        d = DATA['layer1_deficit_models'][w]
        r[w] = m.var('r.' + w)
        if not d:
            m.row({r[w]: 1, q[w]: -1}, low=0, high=0)
            continue
        expr = {Q: d.get('Q', 0)}
        const = d.get('intercept', 0)
        if 'own' in d:
            expr[q[w]] = expr.get(q[w], 0) + d['own'] / 20
            const -= 80 * d['own'] / 20
        if 'own2' in d:
            expr[own2] = d['own2']
        if 'Q2' in d:
            expr[Q2] = d['Q2']
        delta = m.var('deficit.' + w)
        m.row({delta: 1, **{k: -v for k, v in expr.items()}}, low=const, high=const)
        loss = m.var('clipped_deficit.' + w, low=0)
        active = m.var('clip_positive.' + w, binary=True)
        lo, hi = DATA['deficit_bounds'][w]
        # The provided bounds are rounded: outward padding is numerical only.
        pad = 1e-7
        lo -= pad
        hi += pad
        # loss=max(delta,0). The upper cap q is inactive over every public domain:
        # each deficit upper bound is below this well's minimum requested rate.
        minimum_q = DATA['decision_variables']['fixed'].get(w, domains.get(w, [None])[0])
        assert hi < minimum_q
        m.row({loss: 1, delta: -1}, low=0)
        m.row({loss: 1, delta: -1, active: -lo}, high=-lo)
        m.row({loss: 1, active: -hi}, high=0)
        m.row({r[w]: 1, q[w]: -1, loss: 1}, low=0, high=0)
    Z = m.var('Z')
    m.row({Z: 20, **{v: -1 for v in r.values()}}, low=-600, high=-600)
    Z2 = m.pwl('Z2', Z, **{k: functions['Z2'][k] for k in ('nodes', 'values')})
    ext = DATA['experimental_extension']
    regimes = {}
    threshold = ext['regime_threshold']
    for w in ext['wells']:
        regimes[w] = m.var('regime.' + w, binary=True)
        lo, hi = domains[w]
        # y=0 => q<=threshold; y=1 => q>=threshold; equality in either.
        m.row({q[w]: 1, regimes[w]: -(hi-threshold)}, high=threshold)
        m.row({q[w]: 1, regimes[w]: -(threshold-lo)}, low=lo)
    m.row({q[w]: 1 for w in ext['wells']}, high=ext['group_capacity'])
    m.row({v: 1 for v in regimes.values()}, high=ext['max_high_regimes'])
    fw = DATA['layer2']['FWIT']['coefficients']
    m.row({Z: fw['Z']}, high=epsilon-fw['intercept'])
    fo = DATA['layer2']['FOPT']['coefficients']
    for i, w in enumerate(WELLS, 1):
        m.cost[r[w]] = -fo[f'r{i}'] / 20000  # scale objective by 1000
    m.cost[Z2] = -fo['Z2'] / 1000
    return m, q, r, regimes, Q, Z, Z2


def interpolate(x, spec):
    nodes, values = spec['nodes'], spec['values']
    if x < nodes[0]-1e-6 or x > nodes[-1]+1e-6:
        raise ValueError('PWL argument outside public nodes')
    for j in range(len(nodes)-1):
        if x <= nodes[j+1]+1e-9:
            t = (x-nodes[j])/(nodes[j+1]-nodes[j])
            return values[j] + t*(values[j+1]-values[j])
    return values[-1]


def verify(values, epsilon):
    """Independent direct evaluation of the public functions and constraints."""
    q = values['requested']
    r = values['realized']
    Q = (sum(q.values())-600)/20
    funcs = DATA['pwl_functions']
    for w in WELLS:
        d = DATA['layer1_deficit_models'][w]
        own = (q[w]-80)/20
        deficit = d.get('intercept', 0) + d.get('own', 0)*own + d.get('Q', 0)*Q
        if 'own2' in d:
            deficit += d['own2']*interpolate(own, funcs['own2_INJECT3'])
        if 'Q2' in d:
            deficit += d['Q2']*interpolate(Q, funcs['Q2'])
        target = q[w]-min(max(deficit, 0), q[w])
        if abs(target-r[w]) > 2e-5:
            raise ValueError(f'clipping residual for {w}: {target-r[w]}')
    Z = (sum(r.values())-600)/20
    fo = DATA['layer2']['FOPT']['coefficients']
    fopt = fo['intercept'] + sum(fo[f'r{i}']*(r[w]-80)/20 for i, w in enumerate(WELLS, 1)) + fo['Z2']*interpolate(Z, funcs['Z2'])
    fw = DATA['layer2']['FWIT']['coefficients']
    fwit = fw['intercept']+fw['Z']*Z
    if sum(q.values()) > DATA['decision_variables']['capacity_requested']+1e-5 or fwit > epsilon+1e-4:
        raise ValueError('capacity or epsilon violation')
    ext = DATA['experimental_extension']
    if sum(q[w] for w in ext['wells']) > ext['group_capacity']+1e-5 or sum(values['regimes'].values()) > ext['max_high_regimes']:
        raise ValueError('regime capacity violation')
    for w, y in values['regimes'].items():
        if (y == 0 and q[w] > ext['regime_threshold']+1e-5) or (y == 1 and q[w] < ext['regime_threshold']-1e-5):
            raise ValueError('regime threshold violation')
    return fopt, fwit


def run(epsilon):
    result = {'status': 'error', 'epsilon_FWIT': epsilon, 'requested': None, 'realized': None,
              'R': None, 'FOPT': None, 'FWIT': None, 'solver_gap': None, 'regimes': None}
    try:
        if not math.isfinite(epsilon):
            raise ValueError('epsilon must be finite')
        m, q, r, regimes, Q, Z, Z2 = build(epsilon)
        sol = m.solve()
        if sol.status == 2:
            result['status'] = 'infeasible'
            return result
        if sol.x is None:
            result['status'] = 'solver_error'
            result['message'] = sol.message
            return result
        v = sol.x
        result['requested'] = {w: float(v[q[w]]) for w in WELLS}
        result['realized'] = {w: float(v[r[w]]) for w in WELLS}
        result['regimes'] = {w: int(round(v[regimes[w]])) for w in regimes}
        result['R'] = float(sum(result['realized'].values()))
        result['FOPT'], result['FWIT'] = verify(result, epsilon)
        result['solver_gap'] = float(sol.mip_gap) if getattr(sol, 'mip_gap', None) is not None else None
        result['status'] = 'optimal' if sol.status == 0 else 'feasible_limit'
        return result
    except Exception as exc:
        result['status'] = 'error'
        result['message'] = str(exc)
        return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', required=True, type=float)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    result = run(args.epsilon)
    Path(args.output).write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    return 0 if result['status'] in ('optimal', 'infeasible') else 1


if __name__ == '__main__':
    sys.exit(main())
