#!/usr/bin/env python3
"""Exact MILP for the public P2 v3 mathematical problem."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.names, self.low, self.high, self.integer = [], [], [], []
        self.rows, self.row_low, self.row_high, self.labels = [], [], [], []
        self.objective = {}

    def var(self, name, lo=-math.inf, hi=math.inf, integer=False):
        i = len(self.names)
        self.names.append(name)
        self.low.append(lo)
        self.high.append(hi)
        self.integer.append(int(integer))
        return i

    def row(self, label, terms, lo=-math.inf, hi=math.inf):
        self.labels.append(label)
        self.rows.append({i: float(v) for i, v in terms.items() if v})
        self.row_low.append(lo)
        self.row_high.append(hi)

    def eq(self, label, terms, rhs=0):
        self.row(label, terms, rhs, rhs)

    def le(self, label, terms, rhs):
        self.row(label, terms, hi=rhs)

    def ge(self, label, terms, rhs):
        self.row(label, terms, lo=rhs)

    def pwl(self, label, x, function):
        """Exact graph using one selected segment and its local fraction."""
        nodes, values = function['nodes'], function['values']
        y = self.var(label)
        segments = []
        for j in range(len(nodes) - 1):
            b = self.var(f'{label}.segment[{j}]', 0, 1, True)
            t = self.var(f'{label}.fraction[{j}]', 0, 1)
            self.le(f'{label}.fraction_active[{j}]', {t: 1, b: -1}, 0)
            segments.append((b, t))
        self.eq(f'{label}.select_one', {b: 1 for b, _ in segments}, 1)
        xt = {x: 1}
        yt = {y: 1}
        for j, (b, t) in enumerate(segments):
            xt[b], xt[t] = -nodes[j], -(nodes[j + 1] - nodes[j])
            yt[b], yt[t] = -values[j], -(values[j + 1] - values[j])
        self.eq(f'{label}.argument', xt)
        self.eq(f'{label}.value', yt)
        return y

    def matrices(self):
        rr, cc, vv = [], [], []
        for r, terms in enumerate(self.rows):
            for c, value in terms.items():
                rr.append(r); cc.append(c); vv.append(value)
        a = coo_array((np.asarray(vv), (np.asarray(rr, dtype=np.int32),
                                      np.asarray(cc, dtype=np.int32))),
                      shape=(len(self.rows), len(self.names))).tocsc()
        c = np.zeros(len(self.names))
        for i, v in self.objective.items():
            c[i] = v
        return c, a


def build(problem, epsilon):
    m = Model()
    wells = problem['wells']
    dv = problem['decision_variables']
    q = {}
    for w in wells:
        if w in dv['fixed']:
            value = dv['fixed'][w]
            q[w] = m.var(f'q.{w}', value, value)
        else:
            lo, hi = dv['domains'][w]
            q[w] = m.var(f'q.{w}', lo, hi)
    m.le('capacity_requested', {q[w]: 1 for w in wells}, dv['capacity_requested'])
    Q = m.var('Q')
    m.eq('Q_normalization', {Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var('own.INJECT3')
    m.eq('own3_normalization', {own3: 20, q['INJECT3']: -1}, -80)
    pwls = problem['pwl_functions']
    own2 = m.pwl('PWL.own2_INJECT3', own3, pwls['own2_INJECT3'])
    Q2 = m.pwl('PWL.Q2', Q, pwls['Q2'])
    r = {}
    for w in wells:
        terms = problem['layer1_deficit_models'][w]
        if not terms:
            r[w] = m.var(f'r.{w}')
            m.eq(f'realized.{w}', {r[w]: 1, q[w]: -1})
            continue
        d = m.var(f'deficit.{w}')
        own_coef = terms.get('own', 0) / 20
        expr = {d: 1, Q: -terms.get('Q', 0), q[w]: -own_coef}
        if w == 'INJECT3':
            expr[own2] = -terms['own2']
            expr[Q2] = -terms['Q2']
        m.eq(f'deficit_function.{w}', expr,
             terms.get('intercept', 0) - 80 * own_coef)
        # The public upper deficit bound is strictly below this well's
        # minimum requested rate. Thus clip(d,0,q) = max(d,0) throughout
        # the original feasible domain. Bounds are Big-M data, not rows.
        L, U = problem['deficit_bounds'][w]
        qmin = dv['fixed'].get(w, dv['domains'].get(w, [None])[0])
        if U >= qmin:
            raise ValueError(f'Upper clipping cannot be eliminated for {w}')
        s = m.var(f'positive_deficit.{w}')
        h = m.var(f'positive_branch.{w}', 0, 1, True)
        m.ge(f'clip_lower_zero.{w}', {s: 1}, 0)
        m.ge(f'clip_lower_deficit.{w}', {s: 1, d: -1}, 0)
        m.le(f'clip_upper_zero.{w}', {s: 1, h: -U}, 0)
        m.le(f'clip_upper_deficit.{w}', {s: 1, d: -1, h: -L}, -L)
        r[w] = m.var(f'r.{w}')
        m.eq(f'realized.{w}', {r[w]: 1, q[w]: -1, s: 1})
    R = m.var('R')
    m.eq('realized_total', {R: 1, **{r[w]: -1 for w in wells}})
    Z = m.var('Z')
    m.eq('Z_normalization', {Z: 20, R: -1}, -600)
    Z2 = m.pwl('PWL.Z2', Z, pwls['Z2'])
    fc = problem['layer2']['FOPT']['coefficients']
    F = m.var('FOPT')
    fterms = {F: 1, Z2: -fc['Z2']}
    for i, w in enumerate(wells, 1):
        fterms[r[w]] = -fc[f'r{i}'] / 20
    m.eq('FOPT_function', fterms,
         fc['intercept'] - sum(fc[f'r{i}'] * 4 for i in range(1, len(wells) + 1)))
    fw = problem['layer2']['FWIT']['coefficients']
    W = m.var('FWIT')
    m.eq('FWIT_function', {W: 1, Z: -fw['Z']}, fw['intercept'])
    m.le('epsilon_FWIT', {W: 1}, epsilon)
    m.objective[F] = -1  # scipy minimizes
    regimes = {}
    if 'experimental_extension' in problem:
        e = problem['experimental_extension']
        threshold = e['regime_threshold']
        m.le('experimental_group_capacity',
             {q[w]: 1 for w in e['wells']}, e['group_capacity'])
        for w in e['wells']:
            lo, hi = dv['domains'][w]
            y = m.var(f'regime.{w}', 0, 1, True)
            regimes[w] = y
            m.le(f'regime_upper.{w}', {q[w]: 1, y: -(hi-threshold)}, threshold)
            m.ge(f'regime_lower.{w}', {q[w]: 1, y: -(threshold-lo)}, lo)
        m.le('experimental_max_high_regimes',
             {regimes[w]: 1 for w in e['wells']}, e['max_high_regimes'])
    return m, {'q': q, 'r': r, 'R': R, 'FOPT': F, 'FWIT': W,
               'regimes': regimes}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('--epsilon must be finite')
    p = json.loads(PUBLIC.read_text())
    m, v = build(p, args.epsilon)
    c, a = m.matrices()
    result = milp(c, integrality=np.asarray(m.integer, dtype=np.int32),
                  bounds=Bounds(m.low, m.high),
                  constraints=LinearConstraint(a, m.row_low, m.row_high),
                  options={'mip_rel_gap': 1e-9})
    if result.x is None:
        output = {'status': 'infeasible' if result.status == 2 else 'error',
                  'epsilon_FWIT': args.epsilon, 'requested': None,
                  'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
                  'solver_gap': None, 'message': result.message}
    else:
        x = result.x
        output = {'status': 'optimal' if result.status == 0 else 'limit',
                  'epsilon_FWIT': args.epsilon,
                  'requested': {w: float(x[i]) for w, i in v['q'].items()},
                  'realized': {w: float(x[i]) for w, i in v['r'].items()},
                  'R': float(x[v['R']]), 'FOPT': float(x[v['FOPT']]),
                  'FWIT': float(x[v['FWIT']]),
                  'solver_gap': float(result.mip_gap)}
        if v['regimes']:
            output['regimes'] = {w: int(round(x[i])) for w, i in v['regimes'].items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2) + '\n')
    if result.x is None:
        raise SystemExit(2)


if __name__ == '__main__':
    main()
