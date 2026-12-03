#!/usr/bin/env python3
"""Exact public P2 MILP using scipy/HiGHS; no external data or services."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.lower, self.upper, self.row_names = [], [], [], []
        self.objective = {}

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        j = len(self.names)
        self.names.append(name)
        self.lb.append(0.0 if binary else lo)
        self.ub.append(1.0 if binary else hi)
        self.integrality.append(1 if binary else 0)
        return j

    def row(self, name, terms, lo=-math.inf, hi=math.inf):
        self.row_names.append(name)
        self.rows.append({int(k): float(v) for k, v in terms.items() if v != 0})
        self.lower.append(float(lo))
        self.upper.append(float(hi))

    def pwl(self, label, arg, data):
        xs, ys = data['nodes'], data['values']
        n = len(xs) - 1
        value = self.var(label)
        b = [self.var(f'{label}.segment.{j}', binary=True) for j in range(n)]
        t = [self.var(f'{label}.fraction.{j}', lo=0) for j in range(n)]
        self.row(f'{label}.one_segment', dict.fromkeys(b, 1), lo=1, hi=1)
        for j in range(n):
            self.row(f'{label}.fraction_bound.{j}', {t[j]: 1, b[j]: -1}, hi=0)
        arg_terms = {arg: 1}
        val_terms = {value: 1}
        for j in range(n):
            arg_terms[b[j]] = -xs[j]
            arg_terms[t[j]] = -(xs[j+1]-xs[j])
            val_terms[b[j]] = -ys[j]
            val_terms[t[j]] = -(ys[j+1]-ys[j])
        self.row(f'{label}.argument', arg_terms, lo=0, hi=0)
        self.row(f'{label}.value', val_terms, lo=0, hi=0)
        return value

    def solve(self):
        rr, cc, vv = [], [], []
        for i, row in enumerate(self.rows):
            for j, v in row.items():
                rr.append(i); cc.append(j); vv.append(v)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for j, v in self.objective.items():
            c[j] = -v
        result = milp(c, integrality=np.array(self.integrality),
                      bounds=Bounds(self.lb, self.ub),
                      constraints=LinearConstraint(a, self.lower, self.upper),
                      options={'mip_rel_gap': 1e-9})
        return result

    def export(self, epsilon):
        return {
            'sense': 'maximize', 'parameter': {'epsilon_FWIT': epsilon},
            'variables': [dict(name=n, lower=None if not math.isfinite(l) else l,
                               upper=None if not math.isfinite(u) else u,
                               type='binary' if k else 'continuous')
                          for n, l, u, k in zip(self.names, self.lb, self.ub, self.integrality)],
            'objective': {self.names[j]: v for j, v in self.objective.items()},
            'constraints': [dict(name=n, terms={self.names[j]: v for j, v in row.items()},
                                 lower=None if not math.isfinite(l) else l,
                                 upper=None if not math.isfinite(u) else u)
                            for n, row, l, u in zip(self.row_names, self.rows, self.lower, self.upper)]
        }


def build(p, epsilon):
    m = Model()
    wells = p['wells']
    domains = p['decision_variables']['domains']
    fixed = p['decision_variables']['fixed']
    q = {w: m.var(f'q.{w}', *(fixed[w], fixed[w]) if w in fixed else domains[w]) for w in wells}
    r = {w: m.var(f'r.{w}') for w in wells}
    total_q = m.var('total_requested')
    Q = m.var('Q')
    R = m.var('R')
    Z = m.var('Z')
    m.row('requested_sum', {total_q: 1, **{q[w]: -1 for w in wells}}, lo=0, hi=0)
    m.row('requested_capacity', {total_q: 1}, hi=p['decision_variables']['capacity_requested'])
    m.row('Q_definition', {Q: 20, total_q: -1}, lo=-600, hi=-600)
    m.row('realized_sum', {R: 1, **{r[w]: -1 for w in wells}}, lo=0, hi=0)
    m.row('Z_definition', {Z: 20, R: -1}, lo=-600, hi=-600)
    pwl = p['pwl_functions']
    own3 = m.var('own.INJECT3')
    m.row('own_INJECT3_definition', {own3: 20, q['INJECT3']: -1}, lo=-80, hi=-80)
    own2 = m.pwl('own2_INJECT3', own3, pwl['own2_INJECT3'])
    Q2 = m.pwl('Q2', Q, pwl['Q2'])
    Z2 = m.pwl('Z2', Z, pwl['Z2'])
    for w in wells:
        co = p['layer1_deficit_models'][w]
        d = m.var(f'deficit.{w}')
        # d = intercept + own*(q-80)/20 + Q*Q + own2*PWL + Q2*PWL.
        beta_own = co.get('own', 0)
        terms = {d: 1, q[w]: -beta_own / 20, Q: -co.get('Q', 0)}
        if w == 'INJECT3':
            terms[own2] = -co['own2']
            terms[Q2] = -co['Q2']
        rhs = co.get('intercept', 0) - 4 * beta_own
        m.row(f'deficit_definition.{w}', terms, lo=rhs, hi=rhs)
        if not co:
            # The empty deficit model is identically zero.
            m.row(f'realized_definition.{w}', {r[w]: 1, q[w]: -1}, lo=0, hi=0)
        else:
            c = m.var(f'clipped_deficit.{w}', lo=0)
            y = m.var(f'positive_deficit.{w}', binary=True)
            lo, hi = p['deficit_bounds'][w]
            # Loose outward rounding preserves the conservative interval bounds.
            Mminus = max(0, -lo) + 1e-7
            Mplus = max(0, hi) + 1e-7
            m.row(f'clip_lower.{w}', {c: 1, d: -1}, lo=0)
            m.row(f'clip_upper_negative.{w}', {c: 1, d: -1, y: Mminus}, hi=Mminus)
            m.row(f'clip_upper_positive.{w}', {c: 1, y: -Mplus}, hi=0)
            m.row(f'realized_definition.{w}', {r[w]: 1, q[w]: -1, c: 1}, lo=0, hi=0)
    ext = p.get('experimental_extension')
    regimes = {}
    if ext:
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            y = m.var(f'regime.{w}', binary=True)
            regimes[w] = y
            lo, hi = domains[w]
            # q <= T + (hi-T)y; q >= lo + (T-lo)y.
            m.row(f'regime_upper.{w}', {q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row(f'regime_lower.{w}', {q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row('max_high_regimes', {j: 1 for j in regimes.values()}, hi=ext['max_high_regimes'])
        m.row('experimental_group_capacity', {q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])
    fw = p['layer2']['FWIT']['coefficients']
    m.row('FWIT_epsilon', {Z: fw['Z']}, hi=epsilon-fw['intercept'])
    fc = p['layer2']['FOPT']['coefficients']
    for i, w in enumerate(wells, 1):
        m.objective[r[w]] = fc[f'r{i}'] / 20
    m.objective[Z2] = fc['Z2']
    return m, q, r, R, Z, Z2, regimes


def interpolate(x, table):
    xs, ys = table['nodes'], table['values']
    if x < xs[0]-1e-6 or x > xs[-1]+1e-6:
        raise ValueError('Solution outside interpolation nodes')
    for j in range(len(xs)-1):
        if x <= xs[j+1]+1e-10:
            return ys[j] + (ys[j+1]-ys[j])*(x-xs[j])/(xs[j+1]-xs[j])
    return ys[-1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--epsilon', required=True, type=float)
    ap.add_argument('--output', required=True, type=Path)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error('epsilon must be finite')
    p = json.loads(DATA.read_text())
    model, q, r, R, Z, Z2, regimes = build(p, args.epsilon)
    sol = model.solve()
    if sol.x is None or sol.status != 0:
        result = dict(status='infeasible' if sol.status == 2 else 'solver_error',
                      epsilon_FWIT=args.epsilon, requested=None, realized=None,
                      R=None, FOPT=None, FWIT=None, solver_gap=None)
        if regimes:
            result['regimes'] = None
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2) + '\n')
        return
    x = sol.x
    requested = {w: float(x[j]) for w, j in q.items()}
    realized = {w: float(x[j]) for w, j in r.items()}
    total_r = sum(realized.values())
    z = (total_r-600)/20
    fc = p['layer2']['FOPT']['coefficients']
    fopt = fc['intercept'] + sum(fc[f'r{i}']*(realized[w]-80)/20 for i, w in enumerate(p['wells'], 1))
    fopt += fc['Z2']*interpolate(z, p['pwl_functions']['Z2'])
    fw = p['layer2']['FWIT']['coefficients']
    fwit = fw['intercept'] + fw['Z']*z
    result = dict(status='optimal', epsilon_FWIT=args.epsilon, requested=requested,
                  realized=realized, R=total_r, FOPT=fopt, FWIT=fwit,
                  solver_gap=float(sol.mip_gap))
    if regimes:
        result['regimes'] = {w: int(round(x[j])) for w, j in regimes.items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
