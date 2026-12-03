#!/usr/bin/env python3
"""Exact MILP for the public P2 model. Uses only scipy/HiGHS and the public JSON."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.names, self.lo, self.hi, self.integrality, self.obj = [], [], [], [], []
        self.rows, self.cols, self.data, self.rlo, self.rhi = [], [], [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, integer=False, obj=0):
        idx = len(self.names)
        self.names.append(name); self.lo.append(lo); self.hi.append(hi)
        self.integrality.append(int(integer)); self.obj.append(obj)
        return idx

    def row(self, terms, lo=-np.inf, hi=np.inf):
        k = len(self.rlo)
        for j, a in terms.items():
            if a:
                self.rows.append(k); self.cols.append(j); self.data.append(a)
        self.rlo.append(lo); self.rhi.append(hi)

    def eq(self, terms, rhs=0): self.row(terms, rhs, rhs)

    def pwl(self, name, x, nodes, values):
        """Exact graph of linear interpolation, including every listed breakpoint."""
        n = len(nodes)
        assert n == len(values) and n >= 2 and all(a < b for a, b in zip(nodes, nodes[1:]))
        f = self.var(name, min(values), max(values))
        lam = [self.var(f'{name}_lambda_{j}', 0, 1) for j in range(n)]
        seg = [self.var(f'{name}_segment_{j}', 0, 1, True) for j in range(n-1)]
        self.eq({j: 1 for j in lam}, 1)
        self.eq({j: 1 for j in seg}, 1)
        self.eq({x: 1, **{j: -v for j, v in zip(lam, nodes)}})
        self.eq({f: 1, **{j: -v for j, v in zip(lam, values)}})
        for j in range(n):
            terms = {lam[j]: 1}
            if j: terms[seg[j-1]] = -1
            if j < n-1: terms[seg[j]] = -1
            self.row(terms, hi=0)
        return f

    def solve(self):
        a = coo_matrix((self.data, (self.rows, self.cols)), shape=(len(self.rlo), len(self.names))).tocsr()
        return milp(np.array(self.obj), integrality=np.array(self.integrality),
                    bounds=Bounds(self.lo, self.hi),
                    constraints=LinearConstraint(a, self.rlo, self.rhi),
                    options={'mip_rel_gap': 1e-9})


def build(data, epsilon, experimental=False):
    m = Model()
    wells = data['wells']
    domains = data['decision_variables']['domains']
    q = {}
    for w in wells:
        lo, hi = ([data['decision_variables']['fixed'][w]] * 2 if w in data['decision_variables']['fixed'] else domains[w])
        q[w] = m.var('q_'+w, lo, hi)
    m.row({q[w]: 1 for w in wells}, hi=data['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    p = data['pwl_functions']
    q2 = m.pwl('Q2', Q, p['Q2']['nodes'], p['Q2']['values'])
    own3 = m.var('own_INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    own32 = m.pwl('own2_INJECT3', own3, p['own2_INJECT3']['nodes'], p['own2_INJECT3']['values'])
    r = {}
    for w in wells:
        d = m.var('deficit_'+w)
        coefficients = data['layer1_deficit_models'][w]
        terms = {d: 1}
        for key, coefficient in coefficients.items():
            if key == 'intercept': continue
            if key == 'Q': terms[Q] = terms.get(Q, 0) - coefficient
            elif key == 'own':
                terms[q[w]] = terms.get(q[w], 0) - coefficient/20
            elif key == 'own2': terms[own32] = terms.get(own32, 0) - coefficient
            elif key == 'Q2': terms[q2] = terms.get(q2, 0) - coefficient
            else: raise ValueError('Unknown deficit feature: '+key)
        intercept = coefficients.get('intercept', 0) - coefficients.get('own', 0)*4
        m.eq(terms, intercept)
        c = m.var('clip_'+w, 0)
        r[w] = m.var('r_'+w)
        m.eq({r[w]: 1, q[w]: -1, c: 1})
        L, U = data['deficit_bounds'][w]
        # Since U < the minimum q, clip(d,0,q) = max(d,0) everywhere feasible.
        qmin = data['decision_variables']['fixed'].get(w, domains.get(w, [None])[0])
        assert U < qmin, (w, U, qmin)
        if L == U == 0:
            m.eq({c: 1})
        else:
            y = m.var('positive_'+w, 0, 1, True)
            m.row({c: 1, d: -1}, lo=0)
            m.row({c: 1, y: -U}, hi=0)
            m.row({c: 1, d: -1, y: -L}, hi=-L)
    Z = m.var('Z')
    m.eq({Z: 20, **{r[w]: -1 for w in wells}}, -600)
    z2 = m.pwl('Z2', Z, p['Z2']['nodes'], p['Z2']['values'])
    layer2 = data['layer2']
    fwit_coeff = layer2['FWIT']['coefficients']
    m.row({Z: fwit_coeff['Z']}, hi=epsilon-fwit_coeff['intercept'])
    fopt_coeff = layer2['FOPT']['coefficients']
    for i, w in enumerate(wells, 1):
        m.obj[r[w]] = -fopt_coeff[f'r{i}']/20
    m.obj[z2] = -fopt_coeff['Z2']
    regimes = {}
    if experimental:
        ext = data['experimental_extension']
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            y = regimes[w] = m.var('regime_'+w, 0, 1, True)
            lo, hi = domains[w]
            # y=0 => q<=threshold; y=1 => q>=threshold. Equality belongs to both.
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({regimes[w]: 1 for w in ext['wells']}, hi=ext['max_high_regimes'])
        m.row({q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])
    return m, q, r, Z, regimes


def interpolation(x, spec):
    nodes, values = spec['nodes'], spec['values']
    if x < nodes[0]-1e-7 or x > nodes[-1]+1e-7:
        raise ValueError('PWL argument outside listed nodes')
    x = min(max(x, nodes[0]), nodes[-1])
    for j in range(len(nodes)-1):
        if x <= nodes[j+1]:
            t = (x-nodes[j])/(nodes[j+1]-nodes[j])
            return values[j] + t*(values[j+1]-values[j])
    return values[-1]


def evaluate(data, requested):
    wells = data['wells']; p = data['pwl_functions']
    Q = (sum(requested.values())-600)/20
    own3 = (requested['INJECT3']-80)/20
    own32 = interpolation(own3, p['own2_INJECT3'])
    Q2 = interpolation(Q, p['Q2'])
    realized = {}
    for w in wells:
        b = data['layer1_deficit_models'][w]
        own = (requested[w]-80)/20
        d = b.get('intercept', 0)+b.get('own', 0)*own+b.get('Q', 0)*Q+b.get('own2', 0)*own32+b.get('Q2', 0)*Q2
        realized[w] = requested[w]-min(max(d, 0), requested[w])
    R = sum(realized.values()); Z = (R-600)/20
    z2 = interpolation(Z, p['Z2'])
    co = data['layer2']['FOPT']['coefficients']
    FOPT = co['intercept']+sum(co[f'r{i}']*(realized[w]-80)/20 for i, w in enumerate(wells, 1))+co['Z2']*z2
    cw = data['layer2']['FWIT']['coefficients']
    FWIT = cw['intercept']+cw['Z']*Z
    return realized, R, FOPT, FWIT


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--experimental', action='store_true', help='Apply public experimental regime extension')
    args = parser.parse_args()
    if not math.isfinite(args.epsilon): parser.error('--epsilon must be finite')
    data = json.loads(PUBLIC.read_text())
    m, q, r, Z, regimes = build(data, args.epsilon, args.experimental)
    sol = m.solve()
    status = {0:'optimal', 1:'limit', 2:'infeasible', 3:'unbounded', 4:'solver_error'}.get(sol.status, 'solver_error')
    result = {'status': status, 'epsilon_FWIT': args.epsilon, 'requested': None,
              'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
              'solver_gap': float(sol.mip_gap) if getattr(sol, 'mip_gap', None) is not None else None}
    if args.experimental: result['regimes'] = None
    if sol.x is not None:
        requested = {w: float(sol.x[j]) for w, j in q.items()}
        realized, R, FOPT, FWIT = evaluate(data, requested)
        result.update(requested=requested, realized=realized, R=R, FOPT=FOPT, FWIT=FWIT)
        if args.experimental: result['regimes'] = {w: int(round(sol.x[j])) for w, j in regimes.items()}
        err = max(abs(realized[w]-sol.x[j]) for w, j in r.items())
        if err > 1e-5 or FWIT > args.epsilon+1e-4:
            raise RuntimeError(f'MILP solution failed direct evaluation: realized error={err}, FWIT={FWIT}')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    if sol.status not in (0, 2):
        print(sol.message, file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__': sys.exit(main())
