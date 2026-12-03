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
DATA = json.loads((HERE / 'shared' / 'problema_p2_public.json').read_text())


class Expr:
    def __init__(self, terms=None, constant=0.0):
        self.terms = dict(terms or {})
        self.constant = float(constant)

    @staticmethod
    def make(other):
        return other if isinstance(other, Expr) else Expr(constant=other)

    def __add__(self, other):
        other = self.make(other)
        terms = self.terms.copy()
        for k, v in other.terms.items():
            terms[k] = terms.get(k, 0.0) + v
        return Expr(terms, self.constant + other.constant)

    __radd__ = __add__

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + -self.make(other)

    def __rsub__(self, other):
        return self.make(other) - self

    def __mul__(self, scalar):
        return Expr({k: v * scalar for k, v in self.terms.items()}, self.constant * scalar)

    __rmul__ = __mul__


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integer = [], [], [], []
        self.rows = []
        self.pwl_segments = {}

    def var(self, name, lb=-math.inf, ub=math.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lb)
        self.upper.append(1.0 if binary else ub)
        self.integer.append(1 if binary else 0)
        return Expr({i: 1.0})

    def row(self, expr, lb=-math.inf, ub=math.inf, name=''):
        expr = Expr.make(expr)
        self.rows.append((name, expr.terms, lb - expr.constant, ub - expr.constant))

    def eq(self, expr, value=0, name=''):
        self.row(expr, value, value, name)

    def pwl(self, name, x, nodes, values):
        assert len(nodes) == len(values) and len(nodes) >= 2
        assert all(nodes[j] < nodes[j + 1] for j in range(len(nodes) - 1))
        b = [self.var(f'{name}.segment[{j}]', binary=True) for j in range(len(nodes) - 1)]
        a = [self.var(f'{name}.fraction[{j}]', lb=0, ub=1) for j in range(len(nodes) - 1)]
        v = self.var(f'{name}.value')
        self.eq(sum(b), 1, f'{name}.one_segment')
        for j in range(len(b)):
            self.row(a[j] - b[j], ub=0, name=f'{name}.fraction_active[{j}]')
        self.eq(x - sum((nodes[j] * b[j] + (nodes[j + 1] - nodes[j]) * a[j]
                         for j in range(len(b))), 0), name=f'{name}.argument')
        self.eq(v - sum((values[j] * b[j] + (values[j + 1] - values[j]) * a[j]
                         for j in range(len(b))), 0), name=f'{name}.value_graph')
        self.pwl_segments[name] = len(b)
        return v

    def solve(self, objective):
        ri, ci, vals, lows, ups = [], [], [], [], []
        for i, (_, terms, lb, ub) in enumerate(self.rows):
            for k, v in terms.items():
                if v:
                    ri.append(i); ci.append(k); vals.append(v)
            lows.append(lb); ups.append(ub)
        matrix = coo_array((np.asarray(vals, dtype=float),
                            (np.asarray(ri, dtype=np.int32), np.asarray(ci, dtype=np.int32))),
                           shape=(len(self.rows), len(self.names))).tocsr()
        c = np.zeros(len(self.names))
        for k, v in objective.terms.items():
            c[k] -= v
        return milp(c, integrality=np.asarray(self.integer, dtype=np.int32),
                    bounds=Bounds(self.lower, self.upper),
                    constraints=LinearConstraint(matrix, lows, ups),
                    options={'mip_rel_gap': 1e-9})


def build(epsilon):
    p = DATA
    m = Model()
    wells = p['wells']
    q = {w: m.var(f'q.{w}', *(p['decision_variables']['domains'][w]
                                if w in p['decision_variables']['domains'] else
                                [p['decision_variables']['fixed'][w]] * 2)) for w in wells}
    total_q = sum(q.values())
    m.row(total_q, ub=p['decision_variables']['capacity_requested'], name='requested_capacity')
    Q = (total_q - 600) * 0.05
    own3 = (q['INJECT3'] - 80) * 0.05
    pwl = p['pwl_functions']
    own2 = m.pwl('own2_INJECT3', own3, **{k: pwl['own2_INJECT3'][k] for k in ('nodes', 'values')})
    Q2 = m.pwl('Q2', Q, **{k: pwl['Q2'][k] for k in ('nodes', 'values')})
    r = {}
    clip_binaries = {}
    for w in wells:
        coeff = p['layer1_deficit_models'][w]
        d_expr = coeff.get('intercept', 0.0) + coeff.get('own', 0.0) * ((q[w] - 80) * 0.05) + coeff.get('Q', 0.0) * Q
        if w == 'INJECT3':
            d_expr = d_expr + coeff['own2'] * own2 + coeff['Q2'] * Q2
        if not coeff:
            r[w] = q[w]
            continue
        d = m.var(f'deficit.{w}')
        m.eq(d - d_expr, name=f'deficit_definition.{w}')
        t = m.var(f'clipped_deficit.{w}', lb=0)
        y = m.var(f'clip_positive.{w}', binary=True)
        clip_binaries[w] = y
        L, U = p['deficit_bounds'][w]
        # Widen published conservative bounds slightly for decimal and solver tolerances.
        L -= 1e-7
        U += 1e-7
        m.row(t - d, lb=0, name=f'clip_above_deficit.{w}')
        m.row(t - U * y, ub=0, name=f'clip_positive_branch.{w}')
        m.row(t - d - L * y, ub=-L, name=f'clip_zero_branch.{w}')
        # Public U < min(q), so min(max(d,0),q) = max(d,0) everywhere feasible.
        r[w] = m.var(f'r.{w}')
        m.eq(r[w] - q[w] + t, name=f'realized_definition.{w}')
    total_r = sum(r.values())
    Z = (total_r - 600) * 0.05
    Z2 = m.pwl('Z2', Z, **{k: pwl['Z2'][k] for k in ('nodes', 'values')})
    f = p['layer2']['FOPT']['coefficients']
    FOPT = f['intercept'] + sum(f[f'r{i}'] * (r[w] - 80) * 0.05 for i, w in enumerate(wells, 1)) + f['Z2'] * Z2
    fw = p['layer2']['FWIT']['coefficients']
    FWIT = fw['intercept'] + fw['Z'] * Z
    m.row(FWIT, ub=epsilon, name='epsilon_FWIT')
    regimes = {}
    ext = p.get('experimental_extension')
    if ext:
        threshold = ext['regime_threshold']
        for w in ext['wells']:
            y = m.var(f'regime.{w}', binary=True)
            regimes[w] = y
            lo, hi = p['decision_variables']['domains'][w]
            m.row(q[w] - (threshold + (hi - threshold) * y), ub=0, name=f'regime_upper.{w}')
            m.row(q[w] - (lo + (threshold - lo) * y), lb=0, name=f'regime_lower.{w}')
        m.row(sum(regimes.values()), ub=ext['max_high_regimes'], name='max_high_regimes')
        m.row(sum(q[w] for w in ext['wells']), ub=ext['group_capacity'], name='group_capacity')
    return m, q, r, regimes, FOPT, FWIT


def evaluate(expr, solution):
    return expr.constant + sum(solution[k] * v for k, v in expr.terms.items())


def interpolate(x, nodes, values):
    if x < nodes[0] - 1e-5 or x > nodes[-1] + 1e-5:
        raise ValueError('PWL argument outside public node range')
    x = min(max(x, nodes[0]), nodes[-1])
    for j in range(len(nodes) - 1):
        if x <= nodes[j + 1]:
            return values[j] + (x - nodes[j]) * (values[j + 1] - values[j]) / (nodes[j + 1] - nodes[j])
    return values[-1]


def independent_values(requested):
    p = DATA
    wells = p['wells']
    Q = (sum(requested.values()) - 600) / 20
    own = (requested['INJECT3'] - 80) / 20
    pf = p['pwl_functions']
    own2 = interpolate(own, pf['own2_INJECT3']['nodes'], pf['own2_INJECT3']['values'])
    Q2 = interpolate(Q, pf['Q2']['nodes'], pf['Q2']['values'])
    realized = {}
    deficits = {}
    for w in wells:
        c = p['layer1_deficit_models'][w]
        d = c.get('intercept', 0) + c.get('own', 0) * ((requested[w] - 80) / 20) + c.get('Q', 0) * Q
        if w == 'INJECT3':
            d += c['own2'] * own2 + c['Q2'] * Q2
        deficits[w] = d
        realized[w] = requested[w] - min(max(d, 0), requested[w])
    R = sum(realized.values())
    Z = (R - 600) / 20
    Z2 = interpolate(Z, pf['Z2']['nodes'], pf['Z2']['values'])
    f = p['layer2']['FOPT']['coefficients']
    FOPT = f['intercept'] + sum(f[f'r{i}'] * ((realized[w] - 80) / 20) for i, w in enumerate(wells, 1)) + f['Z2'] * Z2
    fw = p['layer2']['FWIT']['coefficients']
    FWIT = fw['intercept'] + fw['Z'] * Z
    return realized, deficits, R, FOPT, FWIT


def run(epsilon):
    if not math.isfinite(epsilon):
        raise ValueError('epsilon must be finite')
    model, q, r, regimes, objective, fwit = build(epsilon)
    res = model.solve(objective)
    statuses = {0: 'optimal', 1: 'limit_reached', 2: 'infeasible', 3: 'unbounded', 4: 'solver_error'}
    out = {'status': statuses.get(res.status, 'solver_error'), 'epsilon_FWIT': epsilon,
           'requested': None, 'realized': None, 'R': None, 'FOPT': None,
           'FWIT': None, 'solver_gap': None}
    if regimes:
        out['regimes'] = None
    if res.x is not None:
        requested = {w: float(evaluate(e, res.x)) for w, e in q.items()}
        realized, deficits, R, FOPT, FWIT = independent_values(requested)
        out.update(requested=requested, realized=realized, R=R, FOPT=FOPT,
                   FWIT=FWIT, solver_gap=float(res.mip_gap) if res.mip_gap is not None else None)
        if regimes:
            out['regimes'] = {w: int(round(evaluate(e, res.x))) for w, e in regimes.items()}
        # Independent nonlinear-looking evaluation is solely of public PWL and clipping graphs.
        checks = {'FOPT': abs(FOPT - evaluate(objective, res.x)),
                  'FWIT': abs(FWIT - evaluate(fwit, res.x)),
                  'realized': max(abs(realized[w] - evaluate(r[w], res.x)) for w in r)}
        out['validation_residuals'] = checks
        feasibility = [sum(requested.values()) - DATA['decision_variables']['capacity_requested'],
                       FWIT - epsilon]
        for w, value in requested.items():
            lo, hi = DATA['decision_variables']['domains'].get(w, [DATA['decision_variables']['fixed'].get(w)] * 2)
            feasibility.extend([lo - value, value - hi])
        if regimes:
            ext = DATA['experimental_extension']
            feasibility.extend([sum(requested[w] for w in ext['wells']) - ext['group_capacity'],
                                sum(out['regimes'].values()) - ext['max_high_regimes']])
            for w, y in out['regimes'].items():
                feasibility.append((requested[w] - ext['regime_threshold']) if y == 0
                                   else (ext['regime_threshold'] - requested[w]))
        out['max_feasibility_violation'] = max(0.0, *feasibility)
        if (checks['FOPT'] > 1e-4 or checks['FWIT'] > 1e-3 or
                checks['realized'] > 1e-5 or out['max_feasibility_violation'] > 1e-4):
            out['status'] = 'validation_error'
    return out, model


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    try:
        result, _ = run(args.epsilon)
    except Exception as exc:
        result = {'status': 'error', 'epsilon_FWIT': args.epsilon, 'requested': None,
                  'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
                  'solver_gap': None, 'regimes': None, 'error': str(exc)}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    if result['status'] not in ('optimal', 'infeasible'):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
