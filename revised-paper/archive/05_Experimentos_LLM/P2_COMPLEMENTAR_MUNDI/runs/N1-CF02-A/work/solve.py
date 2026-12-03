#!/usr/bin/env python3
"""Exact mixed-integer linear model of the public P2 instance."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

BASE = Path(__file__).resolve().parent
DATA = BASE / 'shared' / 'problema_p2_public.json'


class Expr:
    def __init__(self, terms=None, constant=0.0):
        self.terms = dict(terms or {})
        self.constant = float(constant)

    @staticmethod
    def of(value):
        return value if isinstance(value, Expr) else Expr(constant=value)

    def __add__(self, other):
        other = Expr.of(other)
        terms = self.terms.copy()
        for k, v in other.terms.items():
            terms[k] = terms.get(k, 0.0) + v
        return Expr(terms, self.constant + other.constant)

    __radd__ = __add__

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + -Expr.of(other)

    def __rsub__(self, other):
        return Expr.of(other) - self

    def __mul__(self, scalar):
        return Expr({k: v * scalar for k, v in self.terms.items()}, self.constant * scalar)

    __rmul__ = __mul__

    def __truediv__(self, scalar):
        return self * (1 / scalar)

    def value(self, solution):
        return self.constant + sum(v * solution[k] for k, v in self.terms.items())


class Model:
    def __init__(self):
        self.names, self.lower, self.upper, self.integrality = [], [], [], []
        self.rows = []

    def var(self, name, lo=-np.inf, hi=np.inf, binary=False):
        i = len(self.names)
        self.names.append(name)
        self.lower.append(0.0 if binary else lo)
        self.upper.append(1.0 if binary else hi)
        self.integrality.append(1 if binary else 0)
        return Expr({i: 1.0})

    def constrain(self, expr, lo=-np.inf, hi=np.inf):
        expr = Expr.of(expr)
        self.rows.append((expr.terms, lo - expr.constant, hi - expr.constant))

    def equal(self, left, right):
        self.constrain(left - right, 0, 0)

    def le(self, left, right):
        self.constrain(left - right, hi=0)

    def solve(self, objective):
        obj = np.zeros(len(self.names))
        for i, v in objective.terms.items():
            obj[i] = -v
        ri, ci, val = [], [], []
        for k, (terms, _, _) in enumerate(self.rows):
            for i, v in terms.items():
                if v:
                    ri.append(k)
                    ci.append(i)
                    val.append(v)
        matrix = coo_matrix((val, (ri, ci)), shape=(len(self.rows), len(self.names))).tocsr()
        constraint = LinearConstraint(matrix, [r[1] for r in self.rows], [r[2] for r in self.rows])
        result = milp(obj, integrality=np.array(self.integrality),
                      bounds=Bounds(self.lower, self.upper), constraints=constraint,
                      options={'mip_rel_gap': 1e-10})
        return result


def pwl(model, label, x, spec):
    """Exact graph: one active segment and an in-segment displacement."""
    nodes, values = spec['nodes'], spec['values']
    if len(nodes) != len(values) or len(nodes) < 2 or any(b <= a for a, b in zip(nodes, nodes[1:])):
        raise ValueError(f'Invalid public PWL nodes: {label}')
    y = [model.var(f'{label}.segment.{j}', binary=True) for j in range(len(nodes)-1)]
    t = [model.var(f'{label}.distance.{j}', lo=0, hi=nodes[j+1]-nodes[j]) for j in range(len(y))]
    model.equal(sum(y), 1)
    for j in range(len(y)):
        model.le(t[j], (nodes[j+1]-nodes[j])*y[j])
    model.equal(x, sum(nodes[j]*y[j] + t[j] for j in range(len(y))))
    out = model.var(f'{label}.value')
    model.equal(out, sum(values[j]*y[j] + (values[j+1]-values[j])/(nodes[j+1]-nodes[j])*t[j]
                         for j in range(len(y))))
    return out


def interpolate(x, spec):
    nodes, values = spec['nodes'], spec['values']
    tol = 2e-7
    if x < nodes[0]-tol or x > nodes[-1]+tol:
        raise ValueError(f'PWL argument outside public nodes: {x}')
    x = min(max(x, nodes[0]), nodes[-1])
    for j in range(len(nodes)-1):
        if x <= nodes[j+1]:
            return values[j] + (values[j+1]-values[j])*(x-nodes[j])/(nodes[j+1]-nodes[j])
    return values[-1]


def independent_values(data, requested):
    wells = data['wells']
    Q = (sum(requested.values())-600)/20
    deficits = {}
    for well in wells:
        coef = data['layer1_deficit_models'][well]
        own = (requested[well]-80)/20
        deficits[well] = coef.get('intercept', 0) + coef.get('own', 0)*own + coef.get('Q', 0)*Q
        if 'own2' in coef:
            deficits[well] += coef['own2']*interpolate(own, data['pwl_functions']['own2_INJECT3'])
        if 'Q2' in coef:
            deficits[well] += coef['Q2']*interpolate(Q, data['pwl_functions']['Q2'])
    realized = {w: requested[w]-min(max(deficits[w], 0), requested[w]) for w in wells}
    R = sum(realized.values())
    Z = (R-600)/20
    f = data['layer2']['FOPT']['coefficients']
    FOPT = f['intercept'] + sum(f[f'r{i}']*(realized[w]-80)/20 for i, w in enumerate(wells, 1)) + f['Z2']*interpolate(Z, data['pwl_functions']['Z2'])
    fw = data['layer2']['FWIT']['coefficients']
    FWIT = fw['intercept'] + fw['Z']*Z
    return realized, R, FOPT, FWIT, deficits


def optimize(data, epsilon):
    model = Model()
    wells = data['wells']
    q = {}
    for w in wells:
        if w in data['decision_variables']['fixed']:
            q[w] = Expr.of(data['decision_variables']['fixed'][w])
        else:
            lo, hi = data['decision_variables']['domains'][w]
            q[w] = model.var(f'q.{w}', lo, hi)
    model.le(sum(q.values()), data['decision_variables']['capacity_requested'])
    Q = (sum(q.values())-600)/20
    own3 = (q['INJECT3']-80)/20
    own2p = pwl(model, 'own2_INJECT3', own3, data['pwl_functions']['own2_INJECT3'])
    Q2p = pwl(model, 'Q2', Q, data['pwl_functions']['Q2'])
    r, regime = {}, {}
    for w in wells:
        c = data['layer1_deficit_models'][w]
        own = (q[w]-80)/20
        d = c.get('intercept', 0) + c.get('own', 0)*own + c.get('Q', 0)*Q + c.get('own2', 0)*own2p + c.get('Q2', 0)*Q2p
        if not c:
            r[w] = q[w]
            regime[w] = Expr.of(0)
            continue
        # Public conservative bounds are used only to choose valid M values.
        low, high = data['deficit_bounds'][w]
        low -= 1e-7
        high += 1e-7
        if high >= (data['decision_variables']['fixed'].get(w) or data['decision_variables']['domains'][w][0]):
            raise ValueError(f'Cannot simplify upper clipping for {w}')
        z = model.var(f'regime.{w}', binary=True)
        loss = model.var(f'loss.{w}', lo=0)
        model.le(d, high*z)
        model.le(low*(1-z), d)
        model.le(d, loss)
        model.le(loss, high*z)
        model.le(loss, d-low*(1-z))
        r[w] = q[w]-loss
        regime[w] = z
    R = sum(r.values())
    Z = (R-600)/20
    Z2p = pwl(model, 'Z2', Z, data['pwl_functions']['Z2'])
    fc = data['layer2']['FOPT']['coefficients']
    FOPT = fc['intercept'] + sum(fc[f'r{i}']*(r[w]-80)/20 for i, w in enumerate(wells, 1)) + fc['Z2']*Z2p
    wc = data['layer2']['FWIT']['coefficients']
    FWIT = wc['intercept'] + wc['Z']*Z
    model.le(FWIT, epsilon)
    result = model.solve(FOPT)
    if result.x is None:
        return {'status': {2: 'infeasible', 3: 'unbounded'}.get(result.status, 'error'),
                'epsilon_FWIT': epsilon, 'requested': None, 'realized': None, 'R': None,
                'FOPT': None, 'FWIT': None, 'solver_gap': None,
                'message': result.message}
    x = result.x
    requested = {w: q[w].value(x) for w in wells}
    calculated_r, calculated_R, calculated_f, calculated_fw, deficits = independent_values(data, requested)
    modeled_r = {w: r[w].value(x) for w in wells}
    errors = {'realized': max(abs(calculated_r[w]-modeled_r[w]) for w in wells),
              'FOPT': abs(calculated_f-FOPT.value(x)), 'FWIT': abs(calculated_fw-FWIT.value(x))}
    if errors['realized'] > 2e-5 or errors['FOPT'] > 0.05 or errors['FWIT'] > 0.05 or calculated_fw > epsilon+0.01:
        return {'status': 'error', 'epsilon_FWIT': epsilon, 'requested': requested,
                'realized': calculated_r, 'R': calculated_R, 'FOPT': calculated_f,
                'FWIT': calculated_fw, 'solver_gap': getattr(result, 'mip_gap', None),
                'validation_errors': errors, 'message': 'Independent evaluation differs from MILP or exceeds epsilon'}
    return {'status': 'optimal' if result.status == 0 else 'feasible', 'epsilon_FWIT': epsilon,
            'requested': requested, 'realized': calculated_r, 'R': calculated_R,
            'FOPT': calculated_f, 'FWIT': calculated_fw,
            'solver_gap': float(result.mip_gap) if getattr(result, 'mip_gap', None) is not None else None,
            'regimes': {w: int(round(regime[w].value(x))) for w in wells}}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--epsilon', type=float, required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    if not math.isfinite(args.epsilon):
        parser.error('--epsilon must be finite')
    with DATA.open() as file:
        data = json.load(file)
    try:
        outcome = optimize(data, args.epsilon)
    except Exception as exc:
        outcome = {'status': 'error', 'epsilon_FWIT': args.epsilon, 'requested': None,
                   'realized': None, 'R': None, 'FOPT': None, 'FWIT': None,
                   'solver_gap': None, 'message': f'{type(exc).__name__}: {exc}'}
    Path(args.output).write_text(json.dumps(outcome, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
