#!/usr/bin/env python3
"""Exact public P2 MILP, solved with SciPy/HiGHS (no external data)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array


ROOT = Path(__file__).resolve().parent


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows, self.row_lower, self.row_upper = [], [], []

    def var(self, name, lo=-math.inf, hi=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0 if binary else lo)
        self.upper.append(1 if binary else hi)
        self.integer.append(1 if binary else 0)
        return i

    def row(self, terms, lo=-math.inf, hi=math.inf):
        self.rows.append({i: float(v) for i, v in terms.items() if v})
        self.row_lower.append(lo)
        self.row_upper.append(hi)

    def eq(self, terms, value=0):
        self.row(terms, value, value)

    def matrix(self):
        ri, ci, data = [], [], []
        for j, row in enumerate(self.rows):
            for i, value in row.items():
                ri.append(j)
                ci.append(i)
                data.append(value)
        return coo_array((np.asarray(data), (np.asarray(ri, dtype=np.int32),
                                           np.asarray(ci, dtype=np.int32))),
                         shape=(len(self.rows), len(self.names))).tocsr()


def pwl(model, label, x, definition):
    """One active public interval: x=sum(a_j s_j+dx_j t_j), 0<=t_j<=s_j."""
    nodes, values = definition['nodes'], definition['values']
    assert len(nodes) == len(values) and all(b > a for a, b in zip(nodes, nodes[1:]))
    f = model.var(label)
    segments = [model.var(f'{label}.s{j}', binary=True) for j in range(len(nodes)-1)]
    positions = [model.var(f'{label}.t{j}', lo=0) for j in range(len(segments))]
    model.eq({s: 1 for s in segments}, 1)
    for s, t in zip(segments, positions):
        model.row({t: 1, s: -1}, hi=0)
    xr = {x: 1}
    fr = {f: 1}
    for j, (s, t) in enumerate(zip(segments, positions)):
        xr[s] = -nodes[j]
        xr[t] = -(nodes[j+1]-nodes[j])
        fr[s] = -values[j]
        fr[t] = -(values[j+1]-values[j])
    model.eq(xr)
    model.eq(fr)
    return f


def build(p, epsilon):
    m = Model()
    wells = p['wells']
    dv = p['decision_variables']
    q = {}
    for w in wells:
        if w in dv['fixed']:
            lo = hi = dv['fixed'][w]
        else:
            lo, hi = dv['domains'][w]
        q[w] = m.var('q.'+w, lo, hi)
    m.row({q[w]: 1 for w in wells}, hi=dv['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var('own.INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    own2 = pwl(m, 'pwl.own2_INJECT3', own3, p['pwl_functions']['own2_INJECT3'])
    Q2 = pwl(m, 'pwl.Q2', Q, p['pwl_functions']['Q2'])

    r = {}
    for w in wells:
        r[w] = m.var('r.'+w, lo=0)
        terms = {q[w]: 0, Q: -p['layer1_deficit_models'][w].get('Q', 0)}
        spec = p['layer1_deficit_models'][w]
        # d = intercept + own*(q-80)/20 + Q*coef + PWL terms.
        terms[q[w]] -= spec.get('own', 0)/20
        rhs = spec.get('intercept', 0) - 4*spec.get('own', 0)
        if w == 'INJECT3':
            terms[own2] = -spec['own2']
            terms[Q2] = -spec['Q2']
        d = m.var('d.'+w)
        terms[d] = 1
        m.eq(terms, rhs)
        if spec:
            L, U = p['deficit_bounds'][w]
            qmin = dv['fixed'].get(w, dv['domains'].get(w, [math.inf])[0])
            if not (L <= 0 <= U < qmin):
                raise ValueError(f'Public deficit bounds cannot justify two-branch clip for {w}')
            # The supplied interval is used only as a valid disjunction constant.
            L -= 1e-8
            U += 1e-8
            clipped = m.var('clip.'+w, lo=0)
            positive = m.var('positive.'+w, binary=True)
            m.row({clipped: 1, d: -1}, lo=0)
            m.row({clipped: 1, positive: -U}, hi=0)
            m.row({clipped: 1, d: -1, positive: -L}, hi=-L)
            m.eq({r[w]: 1, q[w]: -1, clipped: 1})
        else:
            m.eq({r[w]: 1, q[w]: -1})
    R = m.var('R')
    m.eq({R: 1, **{r[w]: -1 for w in wells}})
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z2 = pwl(m, 'pwl.Z2', Z, p['pwl_functions']['Z2'])
    fw = p['layer2']['FWIT']['coefficients']
    m.row({Z: fw['Z']}, hi=epsilon-fw['intercept'])

    ext = p.get('experimental_extension')
    regimes = {}
    if ext:
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            y = m.var('regime.'+w, binary=True)
            regimes[w] = y
            lo, hi = dv['domains'][w]
            # y=0: lo<=q<=T; y=1: T<=q<=hi; equality permits either.
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({v: 1 for v in regimes.values()}, hi=ext['max_high_regimes'])
        m.row({q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])

    fc = p['layer2']['FOPT']['coefficients']
    objective = np.zeros(len(m.names))
    for j, w in enumerate(wells, 1):
        objective[r[w]] = -fc[f'r{j}']/20
    objective[Z2] = -fc['Z2']
    return m, objective, q, r, regimes


def interpolate(x, spec):
    xs, ys = spec['nodes'], spec['values']
    for j in range(len(xs)-1):
        if x <= xs[j+1] + 1e-7:
            return ys[j] + (ys[j+1]-ys[j])*(x-xs[j])/(xs[j+1]-xs[j])
    raise ValueError('PWL argument outside public nodes')


def evaluate(p, q):
    wells = p['wells']
    Q = (sum(q.values())-600)/20
    r = {}
    for w in wells:
        spec = p['layer1_deficit_models'][w]
        own = (q[w]-80)/20
        d = spec.get('intercept', 0)+spec.get('own', 0)*own+spec.get('Q', 0)*Q
        if w == 'INJECT3':
            d += spec['own2']*interpolate(own, p['pwl_functions']['own2_INJECT3'])
            d += spec['Q2']*interpolate(Q, p['pwl_functions']['Q2'])
        r[w] = q[w]-min(max(d, 0), q[w])
    R = sum(r.values())
    Z = (R-600)/20
    fc = p['layer2']['FOPT']['coefficients']
    fopt = fc['intercept'] + sum(fc[f'r{j}']*(r[w]-80)/20 for j,w in enumerate(wells,1))
    fopt += fc['Z2']*interpolate(Z, p['pwl_functions']['Z2'])
    fw = p['layer2']['FWIT']['coefficients']
    fwit = fw['intercept']+fw['Z']*Z
    return r, R, fopt, fwit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--epsilon', required=True, type=float)
    ap.add_argument('--output', required=True, type=Path)
    args = ap.parse_args()
    if not math.isfinite(args.epsilon):
        ap.error('epsilon must be finite')
    p = json.loads((ROOT/'shared/problema_p2_public.json').read_text())
    m, objective, qv, rv, yv = build(p, args.epsilon)
    result = milp(objective, integrality=np.asarray(m.integer, dtype=np.int32),
                  bounds=Bounds(m.lower, m.upper),
                  constraints=LinearConstraint(m.matrix(), m.row_lower, m.row_upper),
                  options={'mip_rel_gap': 1e-8})
    if result.status != 0 or result.x is None:
        raise RuntimeError(f'MILP solve failed: status={result.status}; {result.message}')
    q = {w: float(result.x[i]) for w,i in qv.items()}
    for w, fixed in p['decision_variables']['fixed'].items():
        q[w] = fixed
    r, R, fopt, fwit = evaluate(p, q)
    if fwit > args.epsilon+1e-4:
        raise RuntimeError('Numerical FWIT violation after independent evaluation')
    output = dict(status='optimal', epsilon_FWIT=args.epsilon, requested=q,
                  realized=r, R=R, FOPT=fopt, FWIT=fwit,
                  solver_gap=float(result.mip_gap))
    if yv:
        output['regimes'] = {w: int(round(result.x[i])) for w,i in yv.items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
