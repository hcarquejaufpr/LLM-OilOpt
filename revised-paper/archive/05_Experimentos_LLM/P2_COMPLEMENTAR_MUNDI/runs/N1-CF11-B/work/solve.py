#!/usr/bin/env python3
"""Exact graph MILP for the public P2 instance (SciPy/HiGHS)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / 'shared' / 'problema_p2_public.json'


class Builder:
    def __init__(self):
        self.names, self.lower, self.upper, self.integrality, self.cost = [], [], [], [], []
        self.rows, self.cols, self.data, self.lo, self.hi = [], [], [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integrality.append(int(binary))
        self.cost.append(0.0)
        return i

    def row(self, terms, lo=-math.inf, hi=math.inf):
        k = len(self.lo)
        for i, v in terms.items():
            if v:
                self.rows.append(k)
                self.cols.append(i)
                self.data.append(float(v))
        self.lo.append(lo)
        self.hi.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, label, x, nodes, values):
        """Exact segment graph, with one active segment and adjacent lambdas."""
        n = len(nodes)
        assert n == len(values) and n >= 2
        y = self.var(label)
        lam = [self.var(f'{label}.lambda.{j}', 0, 1) for j in range(n)]
        seg = [self.var(f'{label}.segment.{j}', binary=True) for j in range(n - 1)]
        self.eq({j: 1 for j in lam}, 1)
        self.eq({j: 1 for j in seg}, 1)
        self.eq({x: 1, **{j: -nodes[k] for k, j in enumerate(lam)}}, 0)
        self.eq({y: 1, **{j: -values[k] for k, j in enumerate(lam)}}, 0)
        for k, j in enumerate(lam):
            terms = {j: 1}
            if k > 0:
                terms[seg[k - 1]] = -1
            if k < n - 1:
                terms[seg[k]] = -1
            self.row(terms, hi=0)
        return y

    def solve(self):
        a = coo_array((np.asarray(self.data, dtype=float),
                       (np.asarray(self.rows, dtype=np.int32), np.asarray(self.cols, dtype=np.int32))),
                      shape=(len(self.lo), len(self.names))).tocsr()
        result = milp(np.asarray(self.cost), integrality=np.asarray(self.integrality, dtype=np.int32),
                      bounds=Bounds(self.lower, self.upper),
                      constraints=LinearConstraint(a, self.lo, self.hi),
                      options={'mip_rel_gap': 1e-9})
        return result


def interp(x, table):
    xs, ys = table['nodes'], table['values']
    if x < xs[0] - 1e-7 or x > xs[-1] + 1e-7:
        raise ValueError(f'PWL argument {x} outside public nodes [{xs[0]}, {xs[-1]}]')
    if x <= xs[0]:
        return ys[0]
    for j in range(len(xs) - 1):
        if x <= xs[j + 1]:
            return ys[j] + (ys[j + 1] - ys[j]) * (x - xs[j]) / (xs[j + 1] - xs[j])
    return ys[-1]


def evaluate(p, requested):
    w = p['wells']
    pw = p['pwl_functions']
    Q = (sum(requested.values()) - 600) / 20
    realized = {}
    for name in w:
        q = requested[name]
        own = (q - 80) / 20
        m = p['layer1_deficit_models'][name]
        d = m.get('intercept', 0) + m.get('own', 0) * own + m.get('Q', 0) * Q
        if name == 'INJECT3':
            d += m['own2'] * interp(own, pw['own2_INJECT3'])
            d += m['Q2'] * interp(Q, pw['Q2'])
        realized[name] = q - min(max(d, 0), q)
    R = sum(realized.values())
    Z = (R - 600) / 20
    fc = p['layer2']['FOPT']['coefficients']
    FOPT = fc['intercept'] + sum(fc[f'r{i}'] * (realized[name] - 80) / 20
                                  for i, name in enumerate(w, 1)) + fc['Z2'] * interp(Z, pw['Z2'])
    wc = p['layer2']['FWIT']['coefficients']
    FWIT = wc['intercept'] + wc['Z'] * Z
    return realized, R, FOPT, FWIT


def optimize(p, epsilon):
    b = Builder()
    wells = p['wells']
    dv = p['decision_variables']
    q = {}
    for name in wells:
        if name in dv['fixed']:
            val = dv['fixed'][name]
            q[name] = b.var('q.' + name, val, val)
        else:
            low, high = dv['domains'][name]
            q[name] = b.var('q.' + name, low, high)
    b.row({v: 1 for v in q.values()}, hi=dv['capacity_requested'])
    Q = b.var('Q')
    b.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    pw = p['pwl_functions']
    own3 = b.var('own.INJECT3')
    b.eq({own3: 20, q['INJECT3']: -1}, -80)
    own3sq = b.pwl('own2_INJECT3', own3, **{k: pw['own2_INJECT3'][k] for k in ('nodes', 'values')})
    Qsq = b.pwl('Q2', Q, **{k: pw['Q2'][k] for k in ('nodes', 'values')})
    r = {}
    for name in wells:
        m = p['layer1_deficit_models'][name]
        if not m:
            r[name] = q[name]
            continue
        d = b.var('deficit.' + name)
        terms = {d: 1}
        constant = m.get('intercept', 0) - 4 * m.get('own', 0)
        if 'own' in m:
            terms[q[name]] = -m['own'] / 20
        if 'Q' in m:
            terms[Q] = -m['Q']
        if name == 'INJECT3':
            terms[own3sq] = -m['own2']
            terms[Qsq] = -m['Q2']
        b.eq(terms, constant)
        t = b.var('clipped_deficit.' + name, lo=0)
        active = b.var('positive_deficit.' + name, binary=True)
        L, U = p['deficit_bounds'][name]
        # These public interval bounds only determine safe Big-M constants.
        # Slight outward padding protects against decimal rounding of the bounds.
        L = min(L, 0) - 1e-8
        U = max(U, 0) + 1e-8
        b.row({t: 1, d: -1}, lo=0)
        b.row({t: 1, active: -U}, hi=0)
        b.row({t: 1, d: -1, active: -L}, hi=-L)
        r[name] = b.var('r.' + name)
        b.eq({r[name]: 1, q[name]: -1, t: 1}, 0)
    R = b.var('R')
    b.eq({R: 1, **{v: -1 for v in r.values()}}, 0)
    Z = b.var('Z')
    b.eq({Z: 20, R: -1}, -600)
    Zsq = b.pwl('Z2', Z, **{k: pw['Z2'][k] for k in ('nodes', 'values')})
    fc = p['layer2']['FOPT']['coefficients']
    FOPT = b.var('FOPT')
    terms = {FOPT: 1, Zsq: -fc['Z2']}
    for i, name in enumerate(wells, 1):
        terms[r[name]] = terms.get(r[name], 0) - fc[f'r{i}'] / 20
    b.eq(terms, fc['intercept'] - 4 * sum(fc[f'r{i}'] for i in range(1, 9)))
    wc = p['layer2']['FWIT']['coefficients']
    FWIT = b.var('FWIT')
    b.eq({FWIT: 1, Z: -wc['Z']}, wc['intercept'])
    b.row({FWIT: 1}, hi=epsilon)
    b.cost[FOPT] = -1
    regimes = {}
    if 'experimental_extension' in p:
        e = p['experimental_extension']
        for name in e['wells']:
            y = b.var('regime.' + name, binary=True)
            regimes[name] = y
            low, high = dv['domains'][name]
            threshold = e['regime_threshold']
            # y=0 => q<=threshold; y=1 => q>=threshold.
            b.row({q[name]: 1, y: -(high - threshold)}, hi=threshold)
            b.row({q[name]: 1, y: -(threshold - low)}, lo=low)
        b.row({v: 1 for v in regimes.values()}, hi=e['max_high_regimes'])
        b.row({q[name]: 1 for name in e['wells']}, hi=e['group_capacity'])
    result = b.solve()
    if result.x is None or result.status != 0:
        raise RuntimeError(f'MILP failed: status={result.status}, message={result.message}')
    requested = {name: float(result.x[q[name]]) for name in wells}
    realized, Rval, Fval, Wval = evaluate(p, requested)
    if Wval > epsilon + 1e-5:
        raise RuntimeError(f'Recomputed FWIT exceeds epsilon by {Wval - epsilon}')
    out = {'status': 'optimal', 'epsilon_FWIT': epsilon,
           'requested': requested, 'realized': realized, 'R': Rval,
           'FOPT': Fval, 'FWIT': Wval, 'solver_gap': float(result.mip_gap)}
    if regimes:
        out['regimes'] = {name: int(round(result.x[y])) for name, y in regimes.items()}
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', required=True, type=float)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('--epsilon must be finite')
    p = json.loads(PUBLIC.read_text())
    solution = optimize(p, args.epsilon)
    args.output.write_text(json.dumps(solution, indent=2) + '\n')


if __name__ == '__main__':
    main()
