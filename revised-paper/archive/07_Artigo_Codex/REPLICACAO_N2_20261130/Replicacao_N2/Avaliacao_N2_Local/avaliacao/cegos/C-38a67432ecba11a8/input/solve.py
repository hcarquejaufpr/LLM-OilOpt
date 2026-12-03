#!/usr/bin/env python3
"""Exact graph MILP for the public P2 problem (SciPy/HiGHS)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

DATA_PATH = Path(__file__).resolve().parent / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.names, self.lo, self.hi, self.integer, self.rows = [], [], [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lo.append(0.0 if binary else lo)
        self.hi.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append((terms, lo, hi))

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, nodes, values):
        """One active segment; t is its fractional position. Endpoints overlap exactly."""
        assert len(nodes) == len(values) and len(nodes) >= 2
        assert all(a < b for a, b in zip(nodes, nodes[1:]))
        y = self.var(name)
        seg = [self.var(f'{name}.seg{j}', binary=True) for j in range(len(nodes)-1)]
        tau = [self.var(f'{name}.tau{j}', lo=0) for j in range(len(seg))]
        self.eq({s: 1 for s in seg}, 1)
        for s, t in zip(seg, tau):
            self.row({t: 1, s: -1}, hi=0)
        self.eq({x: 1, **{s: -nodes[j] for j, s in enumerate(seg)},
                 **{t: -(nodes[j+1]-nodes[j]) for j, t in enumerate(tau)}}, 0)
        self.eq({y: 1, **{s: -values[j] for j, s in enumerate(seg)},
                 **{t: -(values[j+1]-values[j]) for j, t in enumerate(tau)}}, 0)
        return y

    def solve(self, objective):
        a = lil_matrix((len(self.rows), len(self.names)), dtype=float)
        lower, upper = [], []
        for j, (terms, lb, ub) in enumerate(self.rows):
            for i, value in terms.items():
                a[j, i] = value
            lower.append(lb)
            upper.append(ub)
        c = np.zeros(len(self.names))
        c[objective] = -1
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lo, self.hi),
                    constraints=LinearConstraint(a.tocsr(), lower, upper),
                    options={'mip_rel_gap': 1e-9})


def build(data, epsilon):
    m = Model()
    names = data['wells']
    domains = data['decision_variables']['domains']
    q = {}
    for name in names:
        lb, ub = ([data['decision_variables']['fixed'][name]]*2
                  if name in data['decision_variables']['fixed'] else domains[name])
        q[name] = m.var('q.'+name, lb, ub)
    m.row({i: 1 for i in q.values()}, hi=data['decision_variables']['capacity_requested'])

    ext = data['experimental_extension']
    regimes = {}
    threshold = ext['regime_threshold']
    for name in ext['wells']:
        lb, ub = domains[name]
        y = regimes[name] = m.var('regime.'+name, binary=True)
        # y=0 -> q<=threshold; y=1 -> q>=threshold; both at equality.
        m.row({q[name]: 1, y: -(ub-threshold)}, hi=threshold)
        m.row({q[name]: 1, y: -(threshold-lb)}, lo=lb)
    m.row({i: 1 for i in regimes.values()}, hi=ext['max_high_regimes'])
    m.row({q[name]: 1 for name in ext['wells']}, hi=ext['group_capacity'])

    Q = m.var('Q')
    m.eq({Q: 20, **{i: -1 for i in q.values()}}, -600)
    pwl = data['pwl_functions']
    own3 = m.var('own.INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    own2 = m.pwl('pwl.own2_INJECT3', own3,
                 pwl['own2_INJECT3']['nodes'], pwl['own2_INJECT3']['values'])
    Q2 = m.pwl('pwl.Q2', Q, pwl['Q2']['nodes'], pwl['Q2']['values'])

    r = {}
    for name in names:
        dcoef = data['layer1_deficit_models'][name]
        if not dcoef:
            r[name] = q[name]
            continue
        d = m.var('deficit.'+name)
        owncoef = dcoef.get('own', 0.0)
        terms = {d: 1, q[name]: -owncoef/20, Q: -dcoef.get('Q', 0.0)}
        if 'own2' in dcoef:
            terms[own2] = -dcoef['own2']
        if 'Q2' in dcoef:
            terms[Q2] = -dcoef['Q2']
        m.eq(terms, dcoef.get('intercept', 0.0)-4*owncoef)
        L, U = data['deficit_bounds'][name]
        assert L <= 0 <= U
        # Valid public bounds give U < min(q), so clip(d,0,q)=max(d,0).
        qmin = (data['decision_variables']['fixed'].get(name)
                or domains[name][0])
        assert U < qmin
        c = m.var('clip.'+name, lo=0)
        h = m.var('positive.'+name, binary=True)
        m.row({c: 1, d: -1}, lo=0)
        m.row({c: 1, d: -1, h: -L}, hi=-L)
        m.row({c: 1, h: -U}, hi=0)
        r[name] = m.var('r.'+name)
        m.eq({r[name]: 1, q[name]: -1, c: 1}, 0)

    R = m.var('R')
    m.eq({R: 1, **{i: -1 for i in r.values()}}, 0)
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = m.pwl('pwl.Z2', Z, pwl['Z2']['nodes'], pwl['Z2']['values'])
    fcoef = data['layer2']['FOPT']['coefficients']
    FOPT = m.var('FOPT')
    terms = {FOPT: 1, Z2: -fcoef['Z2']}
    for j, name in enumerate(names, 1):
        terms[r[name]] = terms.get(r[name], 0) - fcoef['r'+str(j)]/20
    m.eq(terms, fcoef['intercept']-4*sum(fcoef['r'+str(j)] for j in range(1,9)))
    wcoef = data['layer2']['FWIT']['coefficients']
    FWIT = m.var('FWIT')
    m.eq({FWIT: 1, Z: -wcoef['Z']}, wcoef['intercept'])
    m.row({FWIT: 1}, hi=epsilon)
    return m, q, r, regimes, R, FOPT, FWIT


def result_for(data, epsilon):
    m, q, r, regimes, R, FOPT, FWIT = build(data, epsilon)
    sol = m.solve(FOPT)
    status = {0: 'optimal', 1: 'limit', 2: 'infeasible',
              3: 'unbounded', 4: 'error'}.get(sol.status, 'error')
    out = {'status': status, 'epsilon_FWIT': epsilon, 'requested': None,
           'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
           'solver_gap': None, 'regimes': None}
    if sol.x is not None:
        x = sol.x
        out.update(requested={name: float(x[i]) for name, i in q.items()},
                   realized={name: float(x[i]) for name, i in r.items()},
                   R=float(x[R]), FOPT=float(x[FOPT]), FWIT=float(x[FWIT]),
                   regimes={name: int(round(x[i])) for name, i in regimes.items()},
                   solver_gap=float(sol.mip_gap) if sol.mip_gap is not None else None)
    out['solver_message'] = str(sol.message)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--epsilon', required=True, type=float)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('--epsilon must be finite')
    data = json.loads(DATA_PATH.read_text())
    try:
        out = result_for(data, args.epsilon)
    except Exception as exc:
        out = {'status': 'error', 'epsilon_FWIT': args.epsilon,
               'requested': None, 'realized': None, 'R': None,
               'FOPT': None, 'FWIT': None, 'solver_gap': None,
               'regimes': None, 'solver_message': f'{type(exc).__name__}: {exc}'}
    Path(args.output).write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    if out['status'] != 'optimal':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
