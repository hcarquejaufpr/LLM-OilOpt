#!/usr/bin/env python3
"""Exact disjunctive MILP for the public P2 problem."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.lhs, self.rhs = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(int(binary))
        return i

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append(terms)
        self.lhs.append(lo)
        self.rhs.append(hi)

    def equal(self, terms, value):
        self.row(terms, value, value)

    def solve(self, objective):
        ri, ci, vals = [], [], []
        for j, terms in enumerate(self.rows):
            for i, a in terms.items():
                if a:
                    ri.append(j)
                    ci.append(i)
                    vals.append(a)
        A = coo_matrix((vals, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        c[objective] = -1
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(A, self.lhs, self.rhs),
                    options={"mip_rel_gap": 1e-8, "time_limit": 90})


def pwl(model, name, x, spec):
    """One selected segment with local interpolation; no extrapolation."""
    nodes, values = spec['nodes'], spec['values']
    out = model.var(name)
    b = [model.var(f'{name}_segment_{j}', binary=True) for j in range(len(nodes)-1)]
    t = [model.var(f'{name}_fraction_{j}', lo=0, hi=1) for j in range(len(b))]
    model.equal({k: 1 for k in b}, 1)
    for tj, bj in zip(t, b):
        model.row({tj: 1, bj: -1}, hi=0)
    xr, yr = {x: 1}, {out: 1}
    for j, (bj, tj) in enumerate(zip(b, t)):
        xr[bj], xr[tj] = -nodes[j], -(nodes[j+1]-nodes[j])
        yr[bj], yr[tj] = -values[j], -(values[j+1]-values[j])
    model.equal(xr, 0)
    model.equal(yr, 0)
    return out


def interpolate(x, spec):
    xs, ys = spec['nodes'], spec['values']
    for j in range(len(xs)-1):
        if x <= xs[j+1] + 1e-9:
            return ys[j] + (ys[j+1]-ys[j]) * (x-xs[j]) / (xs[j+1]-xs[j])
    if x <= xs[-1] + 1e-7:
        return ys[-1]
    raise ValueError('PWL argument outside public nodes')


def evaluate(p, q):
    wells = p['wells']
    Q = (sum(q.values())-600)/20
    r = {}
    for w in wells:
        co = p['layer1_deficit_models'][w]
        own = (q[w]-80)/20
        d = co.get('intercept', 0) + co.get('own', 0)*own + co.get('Q', 0)*Q
        if w == 'INJECT3':
            d += co['own2']*interpolate(own, p['pwl_functions']['own2_INJECT3'])
            d += co['Q2']*interpolate(Q, p['pwl_functions']['Q2'])
        r[w] = q[w] - min(max(d, 0), q[w])
    R = sum(r.values())
    Z = (R-600)/20
    fc = p['layer2']['FOPT']['coefficients']
    fopt = fc['intercept'] + sum(fc[f'r{i}']*(r[w]-80)/20 for i, w in enumerate(wells, 1))
    fopt += fc['Z2']*interpolate(Z, p['pwl_functions']['Z2'])
    fw = p['layer2']['FWIT']['coefficients']
    fwit = fw['intercept'] + fw['Z']*Z
    return r, R, fopt, fwit


def build(p, epsilon):
    m = Model()
    wells = p['wells']
    fixed = p['decision_variables']['fixed']
    domains = p['decision_variables']['domains']
    q = {w: m.var('q_'+w, *( (fixed[w], fixed[w]) if w in fixed else domains[w])) for w in wells}
    r = {w: m.var('r_'+w) for w in wells}
    m.row({q[w]: 1 for w in wells}, hi=p['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.equal({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var('own_INJECT3')
    m.equal({own3: 20, q['INJECT3']: -1}, -80)
    own2 = pwl(m, 'own2_INJECT3', own3, p['pwl_functions']['own2_INJECT3'])
    Q2 = pwl(m, 'Q2', Q, p['pwl_functions']['Q2'])
    for w in wells:
        co = p['layer1_deficit_models'][w]
        d = m.var('deficit_'+w)
        # d = intercept + own*(q-80)/20 + Q*Q + PWL terms.
        terms = {d: 1, q[w]: -co.get('own', 0)/20, Q: -co.get('Q', 0)}
        if w == 'INJECT3':
            terms[own2] = -co['own2']
            terms[Q2] = -co['Q2']
        m.equal(terms, co.get('intercept', 0)-4*co.get('own', 0))
        L, U = p['deficit_bounds'][w]
        qmin = fixed[w] if w in fixed else domains[w][0]
        if U >= qmin:
            raise ValueError(f'public bounds do not prove clipping below q for {w}')
        e = m.var('clipped_deficit_'+w, lo=0)
        y = m.var('positive_deficit_'+w, binary=True)
        # e=max(0,d); public bounds are used only as Big-M constants.
        m.row({e: 1, d: -1}, lo=0)
        # e-d <= -L*(1-y).
        m.row({e: 1, d: -1, y: max(0, -L)}, hi=max(0, -L))
        m.row({e: 1, y: -max(0, U)}, hi=0)
        m.equal({r[w]: 1, q[w]: -1, e: 1}, 0)
    R = m.var('R')
    m.equal({R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = m.var('Z')
    m.equal({Z: 20, R: -1}, -600)
    Z2 = pwl(m, 'Z2', Z, p['pwl_functions']['Z2'])
    FOPT = m.var('FOPT')
    fc = p['layer2']['FOPT']['coefficients']
    fterms = {FOPT: 1, Z2: -fc['Z2']}
    for i, w in enumerate(wells, 1):
        fterms[r[w]] = -fc[f'r{i}']/20
    m.equal(fterms, fc['intercept']-4*sum(fc[f'r{i}'] for i in range(1, 9)))
    FWIT = m.var('FWIT')
    fw = p['layer2']['FWIT']['coefficients']
    m.equal({FWIT: 1, Z: -fw['Z']}, fw['intercept'])
    m.row({FWIT: 1}, hi=epsilon)
    regimes = {}
    if 'experimental_extension' in p:
        ex = p['experimental_extension']
        for w in ex['wells']:
            y = m.var('regime_'+w, binary=True)
            regimes[w] = y
            lo, hi = domains[w]
            T = ex['regime_threshold']
            # y=0 => q<=T; y=1 => q>=T. Equality belongs to either.
            m.row({q[w]: 1, y: -(hi-T)}, hi=T)
            m.row({q[w]: 1, y: -(T-lo)}, lo=lo)
        m.row({regimes[w]: 1 for w in ex['wells']}, hi=ex['max_high_regimes'])
        m.row({q[w]: 1 for w in ex['wells']}, hi=ex['group_capacity'])
    return m, q, r, R, FOPT, FWIT, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    p = json.loads((ROOT/'shared/problema_p2_public.json').read_text())
    m, qv, rv, Rv, Fv, Wv, regimes = build(p, args.epsilon)
    result = m.solve(Fv)
    if result.x is None or result.status != 0:
        raise RuntimeError(f'MILP did not reach optimality: {result.message}')
    q = {w: float(result.x[i]) for w, i in qv.items()}
    r, R, FOPT, FWIT = evaluate(p, q)
    if max(abs(r[w]-result.x[rv[w]]) for w in p['wells']) > 1e-4:
        raise RuntimeError('MILP/public function discrepancy')
    if FWIT > args.epsilon + 1e-4:
        raise RuntimeError('reported FWIT exceeds epsilon')
    out = {'status': 'optimal', 'epsilon_FWIT': args.epsilon, 'requested': q,
           'realized': r, 'R': R, 'FOPT': FOPT, 'FWIT': FWIT,
           'solver_gap': float(result.mip_gap)}
    if regimes:
        out['regimes'] = {w: int(round(result.x[i])) for w, i in regimes.items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2) + '\n')


if __name__ == '__main__':
    main()
