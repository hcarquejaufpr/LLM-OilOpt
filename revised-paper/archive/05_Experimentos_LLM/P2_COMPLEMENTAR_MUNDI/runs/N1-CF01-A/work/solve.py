#!/usr/bin/env python3
"""Exact MILP for the public P2 problem. Requires SciPy and NumPy."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

HERE = Path(__file__).resolve().parent
DATA = HERE / 'shared' / 'problema_p2_public.json'


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer, self.cost = [], [], [], [], []
        self.rows, self.lhs, self.rhs = [], [], []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False, cost=0.0):
        j = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integer.append(1 if binary else 0)
        self.cost.append(cost)
        return j

    def row(self, coefficients, lo=-np.inf, hi=np.inf):
        self.rows.append({j: v for j, v in coefficients.items() if v != 0})
        self.lhs.append(lo)
        self.rhs.append(hi)

    def eq(self, coefficients, rhs):
        self.row(coefficients, rhs, rhs)

    def build(self):
        rows, cols, vals = [], [], []
        for i, row in enumerate(self.rows):
            for j, value in row.items():
                rows.append(i)
                cols.append(j)
                vals.append(value)
        a = coo_array((np.array(vals, dtype=float),
                       (np.array(rows, dtype=np.int32), np.array(cols, dtype=np.int32))),
                      shape=(len(self.rows), len(self.names))).tocsr()
        return np.array(self.cost), np.array(self.integer, dtype=np.int32), \
            Bounds(self.lower, self.upper), LinearConstraint(a, self.lhs, self.rhs)


def add_pwl(m, label, argument, nodes, values):
    """Exact graph of linear interpolation on consecutive nodes; no extrapolation."""
    n = len(nodes)
    assert n == len(values) and n >= 2 and all(a < b for a, b in zip(nodes, nodes[1:]))
    value = m.var(label + '_value')
    lam = [m.var(label + '_lambda_' + str(j), lo=0, hi=1) for j in range(n)]
    seg = [m.var(label + '_segment_' + str(j), binary=True) for j in range(n-1)]
    m.eq({j: 1 for j in lam}, 1)
    m.eq({j: 1 for j in seg}, 1)
    m.eq({argument: 1, **{lam[j]: -nodes[j] for j in range(n)}}, 0)
    m.eq({value: 1, **{lam[j]: -values[j] for j in range(n)}}, 0)
    for j in range(n):
        adjacent = ([seg[j-1]] if j > 0 else []) + ([seg[j]] if j < n-1 else [])
        m.row({lam[j]: 1, **{k: -1 for k in adjacent}}, hi=0)
    return value


def construct(data, epsilon):
    m = Model()
    wells = data['wells']
    domains = data['decision_variables']['domains']
    fixed = data['decision_variables']['fixed']
    q, r, d, b = {}, {}, {}, {}
    for w in wells:
        if w in fixed:
            q[w] = m.var('q_' + w, lo=fixed[w], hi=fixed[w])
        else:
            q[w] = m.var('q_' + w, lo=domains[w][0], hi=domains[w][1])
    m.row({q[w]: 1 for w in wells}, hi=data['decision_variables']['capacity_requested'])
    Q = m.var('Q')
    m.eq({Q: 20, **{q[w]: -1 for w in wells}}, -600)
    own3 = m.var('own_INJECT3')
    m.eq({own3: 20, q['INJECT3']: -1}, -80)
    pwl = data['pwl_functions']
    own3_sq = add_pwl(m, 'own2_INJECT3', own3, **{k: pwl['own2_INJECT3'][k] for k in ('nodes', 'values')})
    Q_sq = add_pwl(m, 'Q2', Q, **{k: pwl['Q2'][k] for k in ('nodes', 'values')})

    for w in wells:
        terms = data['layer1_deficit_models'][w]
        if not terms:
            r[w] = m.var('r_' + w)
            m.eq({r[w]: 1, q[w]: -1}, 0)
            continue
        d[w] = m.var('deficit_' + w)
        row = {d[w]: 1}
        intercept = terms.get('intercept', 0)
        if 'own' in terms:
            row[q[w]] = row.get(q[w], 0) - terms['own']/20
            intercept -= 4*terms['own']
        if 'Q' in terms:
            row[Q] = -terms['Q']
        if 'own2' in terms:
            row[own3_sq] = -terms['own2']
        if 'Q2' in terms:
            row[Q_sq] = -terms['Q2']
        m.eq(row, intercept)
        t = m.var('clipped_deficit_' + w, lo=0)
        b[w] = m.var('positive_deficit_' + w, binary=True)
        L, U = data['deficit_bounds'][w]
        if not (L <= 0 <= U and U < (fixed[w] if w in fixed else domains[w][0])):
            raise ValueError('Public bounds do not justify two-regime clipping for ' + w)
        # t=max(0,d). The public bound U<q_min proves min(q,t)=t.
        m.row({t: 1, d[w]: -1}, lo=0)
        m.row({t: 1, b[w]: -U}, hi=0)
        m.row({t: 1, d[w]: -1, b[w]: -L}, hi=-L)
        r[w] = m.var('r_' + w)
        m.eq({r[w]: 1, q[w]: -1, t: 1}, 0)

    R = m.var('R')
    m.eq({R: 1, **{r[w]: -1 for w in wells}}, 0)
    Z = m.var('Z')
    m.eq({Z: 20, R: -1}, -600)
    Z_sq = add_pwl(m, 'Z2', Z, **{k: pwl['Z2'][k] for k in ('nodes', 'values')})
    f = data['layer2']['FOPT']['coefficients']
    for i, w in enumerate(wells, 1):
        m.cost[r[w]] = -f['r' + str(i)]/20
    m.cost[Z_sq] = -f['Z2']
    wit = data['layer2']['FWIT']['coefficients']
    m.row({Z: wit['Z']}, hi=epsilon-wit['intercept'])
    return m, q, r, R, Z, Z_sq, b


def evaluate(data, requested, realized):
    wells = data['wells']
    pwl = data['pwl_functions']
    def interp(name, x):
        ns, vs = pwl[name]['nodes'], pwl[name]['values']
        if x < ns[0]-1e-7 or x > ns[-1]+1e-7:
            raise ValueError('PWL argument outside public nodes: ' + name)
        return float(np.interp(x, ns, vs))
    Q = (sum(requested.values())-600)/20
    expected = {}
    for w in wells:
        terms = data['layer1_deficit_models'][w]
        own = (requested[w]-80)/20
        deficit = (terms.get('intercept', 0) + terms.get('own', 0)*own
                   + terms.get('Q', 0)*Q + (terms['own2']*interp('own2_INJECT3', own) if 'own2' in terms else 0)
                   + terms.get('Q2', 0)*interp('Q2', Q))
        expected[w] = requested[w]-min(requested[w], max(0, deficit))
    R = sum(realized.values())
    Z = (R-600)/20
    f = data['layer2']['FOPT']['coefficients']
    FOPT = f['intercept'] + sum(f['r'+str(i)]*(realized[w]-80)/20 for i,w in enumerate(wells,1)) + f['Z2']*interp('Z2', Z)
    wit = data['layer2']['FWIT']['coefficients']
    FWIT = wit['intercept'] + wit['Z']*Z
    return expected, R, FOPT, FWIT


def solve(epsilon):
    data = json.loads(DATA.read_text())
    m, q, r, Rv, Zv, Zsq, b = construct(data, epsilon)
    cost, integrality, bounds, constraints = m.build()
    result = milp(cost, integrality=integrality, bounds=bounds, constraints=constraints,
                  options={'mip_rel_gap': 1e-9})
    out = {'status': 'error', 'epsilon_FWIT': epsilon, 'requested': None,
           'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
           'solver_gap': None}
    if result.status == 2:
        out['status'] = 'infeasible'
        return out
    if result.x is None:
        out['message'] = result.message
        return out
    x = result.x
    requested = {w: float(x[q[w]]) for w in data['wells']}
    realized = {w: float(x[r[w]]) for w in data['wells']}
    expected, R, FOPT, FWIT = evaluate(data, requested, realized)
    if max(abs(realized[w]-expected[w]) for w in data['wells']) > 2e-5:
        raise RuntimeError('Independent clipping evaluation disagrees with MILP')
    if abs(R-x[Rv]) > 2e-5 or FWIT > epsilon + 2e-4:
        raise RuntimeError('Solution violates public equations or epsilon')
    out.update(status='optimal' if result.status == 0 else 'limit', requested=requested,
               realized=realized, R=R, FOPT=FOPT, FWIT=FWIT,
               solver_gap=float(result.mip_gap) if result.mip_gap is not None else None,
               regimes={w: int(round(x[b[w]])) if w in b else 0 for w in data['wells']})
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', required=True)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    try:
        epsilon = float(args.epsilon)
        if not math.isfinite(epsilon):
            raise ValueError('epsilon must be finite')
        output = solve(epsilon)
    except Exception as exc:
        output = {'status': 'error', 'epsilon_FWIT': None, 'requested': None,
                  'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
                  'solver_gap': None, 'message': str(exc)}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + '\n')
    return 0 if output['status'] in ('optimal', 'infeasible') else 1


if __name__ == '__main__':
    raise SystemExit(main())
