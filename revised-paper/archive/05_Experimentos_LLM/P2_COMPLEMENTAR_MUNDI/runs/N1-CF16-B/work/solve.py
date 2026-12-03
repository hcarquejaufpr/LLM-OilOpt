#!/usr/bin/env python3
"""Exact public P2 MILP, using SciPy/HiGHS."""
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
        self.names, self.lb, self.ub, self.integrality, self.cost = [], [], [], [], []
        self.rows, self.lower, self.upper = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False, cost=0):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(0 if binary else lo)
        self.ub.append(1 if binary else hi)
        self.integrality.append(int(binary))
        self.cost.append(cost)
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        combined = {}
        for i, a in terms:
            combined[i] = combined.get(i, 0) + a
        self.rows.append(combined)
        self.lower.append(lo)
        self.upper.append(hi)

    def equal(self, terms, rhs=0):
        self.row(terms, rhs, rhs)

    def pwl(self, label, x, spec):
        """One chosen closed segment; t is its local interpolation fraction."""
        xs, ys = spec['nodes'], spec['values']
        assert len(xs) == len(ys) and all(b > a for a, b in zip(xs, xs[1:]))
        y = self.var(label)
        segments = []
        for j in range(len(xs)-1):
            b = self.var(f'{label}.segment[{j}]', binary=True)
            t = self.var(f'{label}.fraction[{j}]', lo=0, hi=1)
            self.row([(t, 1), (b, -1)], hi=0)
            segments.append((b, t, j))
        self.equal([(b, 1) for b, _, _ in segments], 1)
        self.equal([(x, 1)] + [(b, -xs[j]) for b, _, j in segments]
                   + [(t, -(xs[j+1]-xs[j])) for _, t, j in segments])
        self.equal([(y, 1)] + [(b, -ys[j]) for b, _, j in segments]
                   + [(t, -(ys[j+1]-ys[j])) for _, t, j in segments])
        return y

    def solve(self):
        rr, cc, vv = [], [], []
        for j, row in enumerate(self.rows):
            for i, a in row.items():
                if a:
                    rr.append(j); cc.append(i); vv.append(a)
        matrix = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        return milp(np.asarray(self.cost), integrality=np.asarray(self.integrality),
                    bounds=Bounds(self.lb, self.ub),
                    constraints=LinearConstraint(matrix, self.lower, self.upper),
                    options={'mip_rel_gap': 1e-9})


def interpolate(x, spec):
    xs, ys = spec['nodes'], spec['values']
    for j in range(len(xs)-1):
        if x <= xs[j+1] + 1e-9:
            return ys[j] + (ys[j+1]-ys[j]) * (x-xs[j]) / (xs[j+1]-xs[j])
    if x <= xs[-1] + 1e-7:
        return ys[-1]
    raise ValueError('PWL argument outside public nodes')


def evaluate(p, q):
    wells = p['wells']; pwl = p['pwl_functions']
    Q = (sum(q.values())-600)/20
    r = {}
    for w in wells:
        m = p['layer1_deficit_models'][w]
        own = (q[w]-80)/20
        d = m.get('intercept', 0) + m.get('own', 0)*own + m.get('Q', 0)*Q
        if w == 'INJECT3':
            d += m['own2']*interpolate(own, pwl['own2_INJECT3'])
            d += m['Q2']*interpolate(Q, pwl['Q2'])
        r[w] = q[w] - min(max(d, 0), q[w])
    R = sum(r.values()); Z = (R-600)/20
    fc = p['layer2']['FOPT']['coefficients']
    FOPT = fc['intercept'] + sum(fc[f'r{i}']*(r[w]-80)/20
                                  for i, w in enumerate(wells, 1))
    FOPT += fc['Z2']*interpolate(Z, pwl['Z2'])
    wc = p['layer2']['FWIT']['coefficients']
    FWIT = wc['intercept'] + wc['Z']*Z
    return r, R, FOPT, FWIT


def build(p, epsilon):
    m = Model(); wells = p['wells']; dec = p['decision_variables']
    q = {}
    for w in wells:
        lo, hi = (dec['fixed'][w], dec['fixed'][w]) if w in dec['fixed'] else dec['domains'][w]
        q[w] = m.var('q.'+w, lo, hi)
    m.row([(q[w], 1) for w in wells], hi=dec['capacity_requested'])
    Q = m.var('Q')
    m.equal([(Q, 20)] + [(q[w], -1) for w in wells], -600)
    own3 = m.var('own.INJECT3')
    m.equal([(own3, 20), (q['INJECT3'], -1)], -80)
    pwl = p['pwl_functions']
    own2 = m.pwl('PWL.own2_INJECT3', own3, pwl['own2_INJECT3'])
    Q2 = m.pwl('PWL.Q2', Q, pwl['Q2'])
    r = {}
    for w in wells:
        spec = p['layer1_deficit_models'][w]
        if not spec:
            r[w] = q[w]
            continue
        d = m.var('deficit.'+w)
        terms = [(d, 1), (q[w], -spec.get('own', 0)/20), (Q, -spec.get('Q', 0))]
        rhs = spec.get('intercept', 0) - 4*spec.get('own', 0)
        if w == 'INJECT3':
            terms += [(own2, -spec['own2']), (Q2, -spec['Q2'])]
        m.equal(terms, rhs)
        c = m.var('clip.'+w, lo=0)
        active = m.var('positive.'+w, binary=True)
        dlo, dhi = p['deficit_bounds'][w]
        # c=max(d,0).  The public valid bound dhi<min(q) makes the upper
        # clipping branch unreachable throughout the feasible set.
        qlo = dec['fixed'][w] if w in dec['fixed'] else dec['domains'][w][0]
        if dhi >= qlo:
            raise ValueError('Public bounds do not validate upper clip inactivity')
        m.row([(c, 1), (d, -1)], lo=0)
        m.row([(c, 1), (d, -1), (active, max(0, -dlo))], hi=max(0, -dlo))
        m.row([(c, 1), (active, -max(0, dhi))], hi=0)
        r[w] = m.var('r.'+w)
        m.equal([(r[w], 1), (q[w], -1), (c, 1)])
    R = m.var('R'); Z = m.var('Z')
    m.equal([(R, 1)] + [(r[w], -1) for w in wells])
    m.equal([(Z, 20), (R, -1)], -600)
    Z2 = m.pwl('PWL.Z2', Z, pwl['Z2'])
    fc = p['layer2']['FOPT']['coefficients']
    F = m.var('FOPT', cost=-1)
    m.equal([(F, 1), (Z2, -fc['Z2'])] +
            [(r[w], -fc[f'r{i}']/20) for i, w in enumerate(wells, 1)],
            fc['intercept'] - 4*sum(fc[f'r{i}'] for i in range(1, len(wells)+1)))
    wc = p['layer2']['FWIT']['coefficients']
    W = m.var('FWIT')
    m.equal([(W, 1), (Z, -wc['Z'])], wc['intercept'])
    m.row([(W, 1)], hi=epsilon)
    regimes = {}
    if 'experimental_extension' in p:
        e = p['experimental_extension']
        for w in e['wells']:
            y = m.var('regime.'+w, binary=True); regimes[w] = y
            lo, hi = (dec['fixed'][w], dec['fixed'][w]) if w in dec['fixed'] else dec['domains'][w]
            T = e['regime_threshold']
            m.row([(q[w], 1), (y, -max(0, T-lo))], lo=T-max(0, T-lo))
            m.row([(q[w], 1), (y, -max(0, hi-T))], hi=T)
        m.row([(regimes[w], 1) for w in e['wells']], hi=e['max_high_regimes'])
        m.row([(q[w], 1) for w in e['wells']], hi=e['group_capacity'])
    return m, q, regimes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('epsilon must be finite')
    p = json.loads((ROOT/'shared/problema_p2_public.json').read_text())
    model, qidx, regimes = build(p, args.epsilon)
    result = model.solve()
    gap = getattr(result, 'mip_gap', None)
    output = {'status': result.message, 'epsilon_FWIT': args.epsilon,
              'solver_gap': float(gap) if gap is not None and math.isfinite(gap) else None}
    if result.x is None:
        output.update(requested=None, realized=None, R=None, FOPT=None, FWIT=None)
    else:
        q = {w: float(result.x[i]) for w, i in qidx.items()}
        r, R, FOPT, FWIT = evaluate(p, q)
        output.update(status='optimal' if result.status == 0 else result.message,
                      requested=q, realized=r, R=R, FOPT=FOPT, FWIT=FWIT)
        if regimes:
            output['regimes'] = {w: int(round(result.x[i])) for w, i in regimes.items()}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False)+'\n')
    if result.status != 0:
        raise SystemExit(2)


if __name__ == '__main__':
    main()
