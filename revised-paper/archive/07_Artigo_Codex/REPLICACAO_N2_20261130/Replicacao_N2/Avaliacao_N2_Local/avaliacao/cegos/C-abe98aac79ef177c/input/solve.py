#!/usr/bin/env python3
"""Exact mixed-integer linear formulation of the public P2 v3 problem."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / 'shared/problema_p2_public.json').read_text())
WELLS = DATA['wells']


class Model:
    def __init__(self):
        self.names, self.lo, self.hi, self.integrality, self.cost = [], [], [], [], []
        self.rows = []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False, cost=0.0):
        i = len(self.names)
        self.names.append(name)
        self.lo.append(0.0 if binary else lo)
        self.hi.append(1.0 if binary else hi)
        self.integrality.append(1 if binary else 0)
        self.cost.append(cost)
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append((dict(terms), lo, hi))

    def eq(self, terms, value=0.0):
        self.row(terms, value, value)

    def solve(self):
        rr, cc, vv = [], [], []
        for k, (terms, _, _) in enumerate(self.rows):
            for j, a in terms.items():
                if a:
                    rr.append(k); cc.append(j); vv.append(a)
        mat = coo_array((np.asarray(vv, dtype=float),
                         (np.asarray(rr, dtype=np.int32), np.asarray(cc, dtype=np.int32))),
                        shape=(len(self.rows), len(self.names))).tocsc()
        return milp(np.asarray(self.cost), integrality=np.asarray(self.integrality, dtype=np.int32),
                    bounds=Bounds(self.lo, self.hi),
                    constraints=LinearConstraint(mat,
                        [r[1] for r in self.rows], [r[2] for r in self.rows]),
                    options={'mip_rel_gap': 1e-9})


def pwl(m, name, x, spec):
    """One selected segment, with an exact continuous position on that segment."""
    nodes, vals = spec['nodes'], spec['values']
    if len(nodes) != len(vals) or len(nodes) < 2 or any(a >= b for a,b in zip(nodes,nodes[1:])):
        raise ValueError('invalid PWL nodes for ' + name)
    y = m.var(name, min(vals), max(vals))
    b, t = [], []
    for j in range(len(nodes)-1):
        b.append(m.var(f'{name}.segment.{j}', binary=True))
        t.append(m.var(f'{name}.position.{j}', 0, 1))
        m.row({t[-1]: 1, b[-1]: -1}, hi=0)
    m.eq({j: 1 for j in b}, 1)
    terms = {x: 1}
    for j in range(len(b)):
        terms[b[j]] = -nodes[j]
        terms[t[j]] = -(nodes[j+1]-nodes[j])
    m.eq(terms)
    terms = {y: 1}
    for j in range(len(b)):
        terms[b[j]] = -vals[j]
        terms[t[j]] = -(vals[j+1]-vals[j])
    m.eq(terms)
    return y


def build(epsilon):
    m = Model()
    q = {}
    for w in WELLS:
        if w in DATA['decision_variables']['fixed']:
            v = DATA['decision_variables']['fixed'][w]
            q[w] = m.var('q.' + w, v, v)
        else:
            lo, hi = DATA['decision_variables']['domains'][w]
            q[w] = m.var('q.' + w, lo, hi)
    m.row({v: 1 for v in q.values()}, hi=DATA['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{v: -1 for v in q.values()}}, -600)
    own = {}
    for w in WELLS:
        own[w] = m.var('own.' + w)
        m.eq({own[w]: 20, q[w]: -1}, -80)
    pwls = DATA['pwl_functions']
    own2 = pwl(m, 'own2_INJECT3', own['INJECT3'], pwls['own2_INJECT3'])
    Q2 = pwl(m, 'Q2', Q, pwls['Q2'])
    r, deficits = {}, {}
    for w in WELLS:
        coeff = DATA['layer1_deficit_models'][w]
        r[w] = m.var('r.' + w)
        if not coeff:
            m.eq({r[w]: 1, q[w]: -1})
            continue
        d = m.var('deficit.' + w)
        deficits[w] = d
        terms = {d: 1}
        feat = {'Q': Q, 'own': own[w], 'own2': own2, 'Q2': Q2}
        for key, var in feat.items():
            if key in coeff:
                terms[var] = terms.get(var, 0) - coeff[key]
        m.eq(terms, coeff.get('intercept', 0))
        L, U = DATA['deficit_bounds'][w]
        qmin = (DATA['decision_variables']['fixed'].get(w) or
                DATA['decision_variables']['domains'][w][0])
        if L > 0 or U < 0 or U >= qmin:
            raise ValueError('invalid auxiliary deficit bounds for ' + w)
        # c = max(0,d) = clip(d,0,q), since d <= U < min(q).
        c = m.var('clipped_deficit.' + w)
        active = m.var('clip_active.' + w, binary=True)
        m.row({d: 1, active: -U}, hi=0)                # d <= U a
        m.row({d: 1, active: L}, lo=L)                 # d >= L(1-a)
        m.row({c: 1, active: -U}, hi=0)                # c <= U a
        m.row({c: 1, d: -1}, lo=0)                     # c >= d
        m.row({c: 1, d: -1, active: -L}, hi=-L)        # c <= d-L(1-a)
        m.row({c: 1}, lo=0)
        m.eq({r[w]: 1, q[w]: -1, c: 1})
    Z = m.var('Z')
    m.eq({Z: 20, **{v: -1 for v in r.values()}}, -600)
    Z2 = pwl(m, 'Z2', Z, pwls['Z2'])
    fopt = m.var('FOPT', cost=-1)
    fc = DATA['layer2']['FOPT']['coefficients']
    terms = {fopt: 1, Z2: -fc['Z2']}
    for i, w in enumerate(WELLS, 1):
        terms[r[w]] = -fc[f'r{i}']/20
    m.eq(terms, fc['intercept'] - sum(fc[f'r{i}']*80/20 for i in range(1,9)))
    fwit = m.var('FWIT')
    wc = DATA['layer2']['FWIT']['coefficients']
    m.eq({fwit: 1, Z: -wc['Z']}, wc['intercept'])
    m.row({fwit: 1}, hi=epsilon)
    regimes = {}
    ext = DATA.get('experimental_extension')
    if ext:
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            lo, hi = DATA['decision_variables']['domains'][w]
            y = m.var('regime.' + w, binary=True)
            regimes[w] = y
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({y: 1 for y in regimes.values()}, hi=ext['max_high_regimes'])
        m.row({q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])
    return m, q, r, fopt, fwit, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', required=True, type=float)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    out = {'epsilon_FWIT': args.epsilon, 'status': 'error', 'requested': None,
           'realized': None, 'R': None, 'FOPT': None, 'FWIT': None, 'solver_gap': None}
    if DATA.get('experimental_extension'):
        out['regimes'] = None
    try:
        if not math.isfinite(args.epsilon):
            raise ValueError('epsilon must be finite')
        m, q, r, fopt, fwit, regimes = build(args.epsilon)
        res = m.solve()
        labels = {0: 'optimal', 1: 'limit', 2: 'infeasible', 3: 'unbounded', 4: 'solver_error'}
        out['status'] = labels.get(res.status, 'solver_error')
        if res.x is not None:
            out['requested'] = {w: float(res.x[j]) for w,j in q.items()}
            out['realized'] = {w: float(res.x[j]) for w,j in r.items()}
            out['R'] = float(sum(out['realized'].values()))
            out['FOPT'] = float(res.x[fopt])
            out['FWIT'] = float(res.x[fwit])
            out['solver_gap'] = float(res.mip_gap) if res.mip_gap is not None else None
            if regimes:
                out['regimes'] = {w: int(round(res.x[j])) for w,j in regimes.items()}
        if res.status not in (0, 2):
            out['error'] = str(res.message)
    except Exception as exc:
        out['error'] = str(exc)
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False) + '\n')
    if out['status'] not in ('optimal', 'infeasible'):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
