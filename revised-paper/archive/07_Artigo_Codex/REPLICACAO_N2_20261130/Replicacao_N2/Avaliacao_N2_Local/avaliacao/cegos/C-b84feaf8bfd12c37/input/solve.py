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
SOURCE = ROOT / 'shared' / 'problema_p2_public.json'


class Builder:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer = [], [], [], []
        self.rows, self.row_lb, self.row_ub, self.labels = [], [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lo)
        self.ub.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, label, coefficients, lo=-np.inf, hi=np.inf):
        self.labels.append(label)
        self.rows.append({i: v for i, v in coefficients.items() if v != 0})
        self.row_lb.append(lo)
        self.row_ub.append(hi)

    def eq(self, label, coefficients, rhs):
        self.row(label, coefficients, rhs, rhs)

    def pwl(self, name, x, function):
        xs, ys = function['nodes'], function['values']
        assert len(xs) == len(ys) and len(xs) >= 2
        assert all(a < b for a, b in zip(xs, xs[1:]))
        y = self.var(name, min(ys), max(ys))
        b = [self.var(f'{name}.segment[{j}]', binary=True) for j in range(len(xs)-1)]
        t = [self.var(f'{name}.fraction[{j}]', 0, 1) for j in range(len(xs)-1)]
        self.eq(f'{name}:one_segment', {v: 1 for v in b}, 1)
        self.eq(f'{name}:argument', {x: 1, **{v: -xs[j] for j, v in enumerate(b)},
                                     **{v: -(xs[j+1]-xs[j]) for j, v in enumerate(t)}}, 0)
        self.eq(f'{name}:ordinate', {y: 1, **{v: -ys[j] for j, v in enumerate(b)},
                                     **{v: -(ys[j+1]-ys[j]) for j, v in enumerate(t)}}, 0)
        for j in range(len(b)):
            self.row(f'{name}:fraction_active[{j}]', {t[j]: 1, b[j]: -1}, hi=0)
        return y

    def matrices(self):
        rr, cc, data = [], [], []
        for j, row in enumerate(self.rows):
            for i, value in row.items():
                rr.append(j); cc.append(i); data.append(value)
        A = coo_matrix((data, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return A, Bounds(self.lb, self.ub), LinearConstraint(A, self.row_lb, self.row_ub)


def build(problem, epsilon):
    b = Builder()
    wells = problem['wells']
    decision = problem['decision_variables']
    q, r = {}, {}
    for w in wells:
        lo, hi = ([decision['fixed'][w]] * 2 if w in decision['fixed']
                  else decision['domains'][w])
        q[w] = b.var('q.' + w, lo, hi)
        r[w] = b.var('r.' + w, 0, hi)
    b.row('requested_capacity', {q[w]: 1 for w in wells}, hi=decision['capacity_requested'])
    Q = b.var('Q')
    b.eq('Q_definition', {Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own = {}
    for w in wells:
        own[w] = b.var('own.' + w)
        b.eq('own_definition.' + w, {own[w]: 20, q[w]: -1}, -80)
    f = problem['pwl_functions']
    own2 = b.pwl('pwl.own2_INJECT3', own['INJECT3'], f['own2_INJECT3'])
    Q2 = b.pwl('pwl.Q2', Q, f['Q2'])
    for w in wells:
        m = problem['layer1_deficit_models'][w]
        if not m:
            b.eq('zero_deficit.' + w, {r[w]: 1, q[w]: -1}, 0)
            continue
        d = b.var('deficit.' + w)
        terms = {d: 1}
        if 'own' in m: terms[own[w]] = -m['own']
        if 'Q' in m: terms[Q] = -m['Q']
        if 'own2' in m: terms[own2] = -m['own2']
        if 'Q2' in m: terms[Q2] = -m['Q2']
        b.eq('deficit_definition.' + w, terms, m.get('intercept', 0))
        # Conservative interval arithmetic over the full requested-rate box.
        qlo = sum(decision['fixed'].get(v, decision['domains'].get(v, [0, 0])[0]) for v in wells)
        qhi = min(decision['capacity_requested'], sum(decision['fixed'].get(v, decision['domains'].get(v, [0, 0])[1]) for v in wells))
        Qlo, Qhi = (qlo-600)/20, (qhi-600)/20
        ol, oh = ((decision['fixed'][w]-80)/20,)*2 if w in decision['fixed'] else tuple((z-80)/20 for z in decision['domains'][w])
        intervals = [(m.get('intercept', 0), m.get('intercept', 0))]
        for key, interval in [('own',(ol,oh)),('Q',(Qlo,Qhi)),('own2',(min(f['own2_INJECT3']['values']),max(f['own2_INJECT3']['values']))),('Q2',(min(f['Q2']['values']),max(f['Q2']['values'])))]:
            if key in m:
                products = [m[key]*z for z in interval]
                intervals.append((min(products), max(products)))
        d_lo = sum(z[0] for z in intervals) - 1e-8
        d_hi = sum(z[1] for z in intervals) + 1e-8
        qmin = decision['fixed'][w] if w in decision['fixed'] else decision['domains'][w][0]
        if d_hi >= qmin:
            raise ValueError(f'Upper clip may activate for {w}; three-branch clipping required')
        c = b.var('clip.' + w, 0, max(0,d_hi))
        y = b.var('clip_positive.' + w, binary=True)
        b.eq('realized_definition.' + w, {r[w]: 1, q[w]: -1, c: 1}, 0)
        b.row('clip_ge_deficit.' + w, {c: 1, d: -1}, lo=0)
        b.row('clip_le_positive_branch.' + w, {c: 1, d: -1, y: max(0,-d_lo)}, hi=max(0,-d_lo))
        b.row('clip_le_zero_branch.' + w, {c: 1, y: -max(0,d_hi)}, hi=0)
    R = b.var('R')
    b.eq('R_definition', {R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = b.var('Z')
    b.eq('Z_definition', {Z: 20, R: -1}, -600)
    Z2 = b.pwl('pwl.Z2', Z, f['Z2'])
    fw = problem['layer2']['FWIT']['coefficients']
    FWIT = b.var('FWIT')
    b.eq('FWIT_definition', {FWIT: 1, Z: -fw['Z']}, fw['intercept'])
    b.row('epsilon_FWIT', {FWIT: 1}, hi=epsilon)
    fc = problem['layer2']['FOPT']['coefficients']
    FOPT = b.var('FOPT')
    terms = {FOPT: 1, Z2: -fc['Z2']}
    rhs = fc['intercept']
    for i,w in enumerate(wells,1):
        terms[r[w]] = -fc[f'r{i}']/20
        rhs -= 4*fc[f'r{i}']
    b.eq('FOPT_definition', terms, rhs)
    regimes = {}
    if 'experimental_extension' in problem:
        ex = problem['experimental_extension']
        for w in ex['wells']:
            y = b.var('regime.' + w, binary=True)
            regimes[w] = y
            lo, hi = decision['domains'][w]
            threshold = ex['regime_threshold']
            b.row('regime_upper.' + w, {q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            b.row('regime_lower.' + w, {q[w]: 1, y: -(threshold-lo)}, lo=lo)
        b.row('regime_cardinality', {i: 1 for i in regimes.values()}, hi=ex['max_high_regimes'])
        b.row('regime_group_capacity', {q[w]: 1 for w in ex['wells']}, hi=ex['group_capacity'])
    return b, dict(q=q,r=r,R=R,FOPT=FOPT,FWIT=FWIT,regimes=regimes)


def solve(epsilon):
    problem = json.loads(SOURCE.read_text())
    b, ids = build(problem, epsilon)
    _, bounds, constraints = b.matrices()
    objective = np.zeros(len(b.names)); objective[ids['FOPT']] = -1
    result = milp(objective, integrality=b.integer, bounds=bounds,
                  constraints=constraints, options={'mip_rel_gap': 1e-9})
    if result.x is None or result.status != 0:
        raise RuntimeError(f'MILP failed: status={result.status}, message={result.message}')
    x = result.x
    out = {'status': 'optimal', 'epsilon_FWIT': epsilon,
           'requested': {w: float(x[i]) for w,i in ids['q'].items()},
           'realized': {w: float(x[i]) for w,i in ids['r'].items()},
           'R': float(x[ids['R']]), 'FOPT': float(x[ids['FOPT']]),
           'FWIT': float(x[ids['FWIT']]), 'solver_gap': float(result.mip_gap)}
    if ids['regimes']:
        out['regimes'] = {w: int(round(x[i])) for w,i in ids['regimes'].items()}
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', required=True, type=float)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    result = solve(args.epsilon)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
