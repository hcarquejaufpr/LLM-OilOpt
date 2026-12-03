#!/usr/bin/env python3
"""Exact mixed-integer linear representation of the public P2 problem."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

SPEC = json.loads((Path(__file__).parent / 'shared/problema_p2_public.json').read_text())
WELLS = SPEC['wells']


class Builder:
    def __init__(self):
        self.names, self.lb, self.ub, self.integrality = [], [], [], []
        self.rows, self.lower, self.upper = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lb.append(lo)
        self.ub.append(hi)
        self.integrality.append(int(binary))
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        self.rows.append({i: v for i, v in terms.items() if v != 0})
        self.lower.append(lo)
        self.upper.append(hi)

    def eq(self, terms, rhs):
        self.row(terms, rhs, rhs)

    def pwl(self, name, x, nodes, values):
        """Disjoint segment selection; either adjacent segment may represent a node."""
        f = self.var(name, min(values), max(values))
        choose, fraction = [], []
        for j in range(len(nodes)-1):
            b = self.var(f'{name}_segment_{j}', 0, 1, True)
            t = self.var(f'{name}_fraction_{j}', 0, 1)
            choose.append(b)
            fraction.append(t)
            self.row({t: 1, b: -1}, hi=0)
        self.eq({b: 1 for b in choose}, 1)
        terms = {x: 1}
        for j, (b, t) in enumerate(zip(choose, fraction)):
            terms[b] = -nodes[j]
            terms[t] = -(nodes[j+1]-nodes[j])
        self.eq(terms, 0)
        terms = {f: 1}
        for j, (b, t) in enumerate(zip(choose, fraction)):
            terms[b] = -values[j]
            terms[t] = -(values[j+1]-values[j])
        self.eq(terms, 0)
        return f

    def solve(self, objective):
        ri, ci, data = [], [], []
        for k, row in enumerate(self.rows):
            for i, v in row.items():
                ri.append(k); ci.append(i); data.append(v)
        mat = coo_matrix((data, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for i, v in objective.items():
            c[i] = v
        result = milp(c, integrality=np.array(self.integrality),
                      bounds=Bounds(self.lb, self.ub),
                      constraints=LinearConstraint(mat, self.lower, self.upper),
                      options={'mip_rel_gap': 1e-9})
        return result


def construct(epsilon):
    s = SPEC
    m = Builder()
    q = {}
    for w in WELLS:
        if w in s['decision_variables']['fixed']:
            v = s['decision_variables']['fixed'][w]
            q[w] = m.var(f'q_{w}', v, v)
        else:
            lo, hi = s['decision_variables']['domains'][w]
            q[w] = m.var(f'q_{w}', lo, hi)
    m.row({q[w]: 1 for w in WELLS}, hi=s['decision_variables']['capacity_requested'])
    Q = m.var('Q', s['pwl_functions']['Q2']['nodes'][0], s['pwl_functions']['Q2']['nodes'][-1])
    m.eq({Q: 20, **{q[w]: -1 for w in WELLS}}, -600)
    Q2 = m.pwl('Q2', Q, **{k: s['pwl_functions']['Q2'][k] for k in ('nodes','values')})
    own3 = m.var('own_INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    own2_3 = m.pwl('own2_INJECT3', own3,
                     s['pwl_functions']['own2_INJECT3']['nodes'],
                     s['pwl_functions']['own2_INJECT3']['values'])
    d, r = {}, {}
    for w in WELLS:
        coef = s['layer1_deficit_models'][w]
        if not coef:
            r[w] = m.var(f'r_{w}')
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        L, U = s['deficit_bounds'][w]
        d[w] = m.var(f'd_{w}')
        terms = {d[w]: 1}
        intercept = coef.get('intercept', 0)
        for k, var in [('Q', Q), ('Q2', Q2), ('own', own3 if w == 'INJECT3' else None),
                       ('own2', own2_3 if w == 'INJECT3' else None)]:
            if k in coef:
                if var is None:
                    own = m.var(f'own_{w}')
                    m.eq({own: 20, q[w]: -1}, -80)
                    var = own
                terms[var] = terms.get(var, 0) - coef[k]
        m.eq(terms, intercept)
        # All public upper deficit bounds are below the corresponding minimum q.
        # Hence clip(d,0,q) = max(0,d) throughout the feasible domain.
        c = m.var(f'clip_{w}', 0, max(0,U))
        b = m.var(f'deficit_positive_{w}', 0, 1, True)
        m.row({c: 1, d[w]: -1}, lo=0)
        m.row({c: 1, b: -U}, hi=0)
        m.row({c: 1, d[w]: -1, b: -L}, hi=-L)
        r[w] = m.var(f'r_{w}')
        m.eq({r[w]: 1, q[w]: -1, c: 1}, 0)
    Z = m.var('Z', s['pwl_functions']['Z2']['nodes'][0], s['pwl_functions']['Z2']['nodes'][-1])
    m.eq({Z: 20, **{r[w]: -1 for w in WELLS}}, -600)
    Z2 = m.pwl('Z2', Z, s['pwl_functions']['Z2']['nodes'], s['pwl_functions']['Z2']['values'])
    fcoef = s['layer2']['FOPT']['coefficients']
    F = m.var('FOPT')
    terms = {F: 1, Z2: -fcoef['Z2']}
    rhs = fcoef['intercept']
    for i, w in enumerate(WELLS, 1):
        beta = fcoef[f'r{i}']
        terms[r[w]] = -beta/20
        rhs -= beta*80/20
    m.eq(terms, rhs)
    wc = s['layer2']['FWIT']['coefficients']
    FW = m.var('FWIT')
    m.eq({FW: 1, Z: -wc['Z']}, wc['intercept'])
    m.row({FW: 1}, hi=epsilon)
    regimes = {}
    ext = s.get('experimental_extension')
    if ext:
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            lo, hi = s['decision_variables']['domains'][w]
            y = m.var(f'regime_{w}', 0, 1, True)
            regimes[w] = y
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({regimes[w]: 1 for w in ext['wells']}, hi=ext['max_high_regimes'])
        m.row({q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])
    return m, q, r, F, FW, regimes


def solve(epsilon):
    m, q, r, F, FW, regimes = construct(epsilon)
    result = m.solve({F: -1})
    status = {0: 'optimal', 1: 'limit_reached', 2: 'infeasible',
              3: 'unbounded', 4: 'solver_error'}.get(result.status, 'solver_error')
    out = {'status': status, 'epsilon_FWIT': epsilon, 'requested': None,
           'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
           'solver_gap': None}
    if result.x is not None:
        x = result.x
        out.update(requested={w: float(x[q[w]]) for w in WELLS},
                   realized={w: float(x[r[w]]) for w in WELLS},
                   R=float(sum(x[r[w]] for w in WELLS)),
                   FOPT=float(x[F]), FWIT=float(x[FW]),
                   solver_gap=float(result.mip_gap) if result.mip_gap is not None else None)
        if regimes:
            out['regimes'] = {w: int(round(x[y])) for w, y in regimes.items()}
    out['solver_message'] = result.message
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('--epsilon must be finite')
    try:
        out = solve(args.epsilon)
    except Exception as exc:
        out = {'status': 'error', 'epsilon_FWIT': args.epsilon, 'requested': None,
               'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
               'solver_gap': None, 'error': str(exc)}
    args.output.write_text(json.dumps(out, indent=2) + '\n')
    if out['status'] != 'optimal':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
