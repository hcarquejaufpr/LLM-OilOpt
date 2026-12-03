#!/usr/bin/env python3
"""Solve the public P2 v3 model as a mixed-integer linear program."""
import argparse
import json
import math
import warnings
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

PUBLIC = Path(__file__).resolve().parent / 'shared' / 'problema_p2_public.json'


class MILP:
    def __init__(self):
        self.names, self.lb, self.ub, self.integer, self.cost = [], [], [], [], []
        self.rows, self.lhs, self.rhs = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, integer=False):
        i = len(self.names)
        self.names.append(name); self.lb.append(lo); self.ub.append(hi)
        self.integer.append(int(integer)); self.cost.append(0.0)
        return i

    def row(self, terms, lo=-np.inf, hi=np.inf):
        d = {}
        for i, v in terms.items():
            d[i] = d.get(i, 0.0) + v
        self.rows.append(d); self.lhs.append(lo); self.rhs.append(hi)

    def solve(self):
        rr, cc, vv = [], [], []
        for j, d in enumerate(self.rows):
            for i, v in d.items():
                if v:
                    rr.append(j); cc.append(i); vv.append(v)
        a = coo_matrix((vv, (rr, cc)), shape=(len(self.rows), len(self.names))).tocsr()
        # SciPy passes this HiGHS option through, although its wrapper warns
        # that the option is not in SciPy's own documented option list.
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore', message='Unrecognized options detected:')
            return milp(np.array(self.cost), integrality=np.array(self.integer),
                        bounds=Bounds(self.lb, self.ub),
                        constraints=LinearConstraint(a, self.lhs, self.rhs),
                        options={'mip_rel_gap': 1e-9,
                                 'mip_feasibility_tolerance': 1e-9})


def pwl(m, name, x, spec):
    nodes, values = spec['nodes'], spec['values']
    if len(nodes) != len(values) or len(nodes) < 2 or any(b <= a for a, b in zip(nodes, nodes[1:])):
        raise ValueError('Invalid PWL nodes: ' + name)
    y = m.var(name)
    b = [m.var(f'{name}_segment_{j}', 0, 1, True) for j in range(len(nodes)-1)]
    t = [m.var(f'{name}_fraction_{j}', 0, 1) for j in range(len(b))]
    m.row({j: 1 for j in b}, 1, 1)
    for tj, bj in zip(t, b):
        m.row({tj: 1, bj: -1}, hi=0)
    terms = {x: 1}
    for j, (bj, tj) in enumerate(zip(b, t)):
        terms[bj] = -nodes[j]
        terms[tj] = -(nodes[j+1]-nodes[j])
    m.row(terms, 0, 0)
    terms = {y: 1}
    for j, (bj, tj) in enumerate(zip(b, t)):
        terms[bj] = -values[j]
        terms[tj] = -(values[j+1]-values[j])
    m.row(terms, 0, 0)
    return y


def clip(m, name, d, q, dmin, dmax, qmax):
    # Auxiliary bounds enter only the M constants; no bound is placed on d or r.
    margin = 1e-6
    c = m.var(name + '_clipped', 0, qmax)
    low, middle, high = [m.var(name + '_' + label, 0, 1, True)
                         for label in ('low', 'middle', 'high')]
    m.row({low: 1, middle: 1, high: 1}, 1, 1)
    m.row({d: 1, low: max(0, dmax)+margin}, hi=max(0, dmax)+margin)
    m.row({d: 1, middle: -(max(0, -dmin)+margin)}, lo=-(max(0, -dmin)+margin))
    m.row({d: 1, q: -1, middle: max(0, dmax)+margin}, hi=max(0, dmax)+margin)
    m.row({d: 1, q: -1, high: -(qmax-dmin+margin)}, lo=-(qmax-dmin+margin))
    m.row({c: 1, low: qmax}, hi=qmax)
    md = max(qmax-dmin, dmax, 0)+margin
    m.row({c: 1, d: -1, middle: md}, hi=md)
    m.row({c: 1, d: -1, middle: -md}, lo=-md)
    m.row({c: 1, q: -1, high: qmax}, hi=qmax)
    m.row({c: 1, q: -1, high: -qmax}, lo=-qmax)
    return c


def build(data, epsilon):
    m = MILP(); wells = data['wells']; dv = data['decision_variables']
    q = {}
    for w in wells:
        lo, hi = ([dv['fixed'][w]]*2 if w in dv['fixed'] else dv['domains'][w])
        q[w] = m.var('q_'+w, lo, hi)
    m.row({q[w]: 1 for w in wells}, hi=dv['capacity_requested'])
    Q = m.var('Q')
    m.row({Q: 20, **{q[w]: -1 for w in wells}}, -600, -600)
    own = {}
    for w in wells:
        own[w] = m.var('own_'+w)
        m.row({own[w]: 20, q[w]: -1}, -80, -80)
    own2 = pwl(m, 'own2_INJECT3', own['INJECT3'], data['pwl_functions']['own2_INJECT3'])
    Q2 = pwl(m, 'Q2', Q, data['pwl_functions']['Q2'])
    deficits = {}; realized = {}
    for w in wells:
        coeff = data['layer1_deficit_models'][w]
        d = m.var('deficit_'+w)
        terms = {d: 1}
        for key, idx in [('Q', Q), ('own', own[w]), ('own2', own2), ('Q2', Q2)]:
            if key in coeff:
                terms[idx] = terms.get(idx, 0)-coeff[key]
        m.row(terms, coeff.get('intercept', 0), coeff.get('intercept', 0))
        deficits[w] = d
        dmin, dmax = data['deficit_bounds'][w]
        qmax = dv['fixed'][w] if w in dv['fixed'] else dv['domains'][w][1]
        c = clip(m, w, d, q[w], dmin, dmax, qmax)
        realized[w] = m.var('r_'+w)
        m.row({realized[w]: 1, q[w]: -1, c: 1}, 0, 0)
    Z = m.var('Z')
    m.row({Z: 20, **{realized[w]: -1 for w in wells}}, -600, -600)
    Z2 = pwl(m, 'Z2', Z, data['pwl_functions']['Z2'])
    fopt = m.var('FOPT'); fo = data['layer2']['FOPT']['coefficients']
    terms = {fopt: 1, Z2: -fo['Z2']}
    for i, w in enumerate(wells, 1):
        terms[realized[w]] = -fo['r'+str(i)]/20
    rhs = fo['intercept'] - sum(fo['r'+str(i)]*80/20 for i in range(1, 9))
    m.row(terms, rhs, rhs)
    fwit = m.var('FWIT'); fw = data['layer2']['FWIT']['coefficients']
    m.row({fwit: 1, Z: -fw['Z']}, fw['intercept'], fw['intercept'])
    m.row({fwit: 1}, hi=epsilon)
    m.cost[fopt] = -1
    regimes = {}
    ext = data.get('experimental_extension')
    if ext:
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            lo, hi = dv['domains'][w]
            y = m.var('regime_'+w, 0, 1, True)
            regimes[w] = y
            m.row({q[w]: 1, y: -(hi-threshold)}, hi=threshold)
            m.row({q[w]: 1, y: -(threshold-lo)}, lo=lo)
        m.row({q[w]: 1 for w in ext['wells']}, hi=ext['group_capacity'])
        m.row({regimes[w]: 1 for w in ext['wells']}, hi=ext['max_high_regimes'])
    return m, q, realized, regimes, fopt, fwit


def interpolate(spec, x):
    nodes, values = spec['nodes'], spec['values']
    if x < nodes[0]-1e-7 or x > nodes[-1]+1e-7:
        raise ValueError('PWL argument outside nodes')
    for j in range(len(nodes)-1):
        if x <= nodes[j+1]+1e-10:
            f = (x-nodes[j])/(nodes[j+1]-nodes[j])
            return values[j]+f*(values[j+1]-values[j])
    return values[-1]


def independent_check(data, requested, realized, fopt, fwit):
    wells = data['wells']; p = data['pwl_functions']
    Q = (sum(requested.values())-600)/20
    q2 = interpolate(p['Q2'], Q)
    own3 = (requested['INJECT3']-80)/20
    own2 = interpolate(p['own2_INJECT3'], own3)
    rcalc = {}
    for w in wells:
        c = data['layer1_deficit_models'][w]
        own = (requested[w]-80)/20
        d = c.get('intercept', 0)+c.get('Q', 0)*Q+c.get('own', 0)*own+c.get('own2', 0)*own2+c.get('Q2', 0)*q2
        rcalc[w] = requested[w]-min(max(d, 0), requested[w])
    Z = (sum(rcalc.values())-600)/20
    fo = data['layer2']['FOPT']['coefficients']
    fc = fo['intercept']+sum(fo['r'+str(i)]*(rcalc[w]-80)/20 for i, w in enumerate(wells, 1))+fo['Z2']*interpolate(p['Z2'], Z)
    fw = data['layer2']['FWIT']['coefficients']
    wc = fw['intercept']+fw['Z']*Z
    return {'max_realized_residual': max(abs(rcalc[w]-realized[w]) for w in wells),
            'FOPT_residual': abs(fc-fopt), 'FWIT_residual': abs(wc-fwit),
            'capacity_requested_slack': data['decision_variables']['capacity_requested']-sum(requested.values())}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    output = {'status': 'error', 'epsilon_FWIT': args.epsilon, 'requested': None,
              'realized': None, 'R': None, 'FOPT': None, 'FWIT': None, 'solver_gap': None}
    try:
        if not math.isfinite(args.epsilon):
            raise ValueError('epsilon must be finite')
        data = json.loads(PUBLIC.read_text())
        m, q, r, regimes, fopt, fwit = build(data, args.epsilon)
        result = m.solve()
        output['status'] = {0: 'optimal', 1: 'limit', 2: 'infeasible', 3: 'unbounded', 4: 'solver_error'}.get(result.status, 'solver_error')
        output['solver_message'] = result.message
        if result.x is not None:
            x = result.x
            output.update(requested={w: float(x[i]) for w, i in q.items()},
                          realized={w: float(x[i]) for w, i in r.items()},
                          R=float(sum(x[i] for i in r.values())),
                          FOPT=float(x[fopt]), FWIT=float(x[fwit]),
                          solver_gap=float(result.mip_gap) if result.mip_gap is not None else None)
            if regimes:
                output['regimes'] = {w: int(round(x[i])) for w, i in regimes.items()}
            output['validation'] = independent_check(data, output['requested'], output['realized'], output['FOPT'], output['FWIT'])
    except Exception as exc:
        output['error'] = str(exc)
    Path(args.output).write_text(json.dumps(output, indent=2, allow_nan=False)+'\n')
    print(output['status'])


if __name__ == '__main__':
    main()
