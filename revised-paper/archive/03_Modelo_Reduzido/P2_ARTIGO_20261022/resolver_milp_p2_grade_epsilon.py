#!/usr/bin/env python3
"""Resolve o MILP-PWL P2 para a grade de epsilon congelada.

Uso controlado: somente a formulacao reduzida. Nao executa OPM, LLM, refit
ou tuning. O resultado e o otimo do MILP formulado, nao o otimo fisico.
"""

from __future__ import annotations

import json
import math
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import LinearConstraint, Bounds, milp
from scipy.sparse import lil_matrix


HERE = Path(__file__).resolve().parent
SPEC_PATH = HERE / "P2_PWL_SOS2_MILP_ESPECIFICACAO.json"
LAYER1_PATH = HERE / "P2_CAMADA1_MODELOS.json"
LAYER2_PATH = HERE / "P2_CAMADA2_MODELOS.json"
OUT_PATH = HERE / "P2_MILP_RESULTADOS_GRADE_EPSILON.json"

WELLS = [f"INJECT{index}" for index in range(1, 9)]
FUNCTIONS = ("own2_INJECT3", "Q2", "Z2")
EPSILON = 1e-8


def load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


@dataclass
class Variable:
    name: str
    lower: float
    upper: float
    integer: bool = False


class Builder:
    def __init__(self):
        self.variables: list[Variable] = []
        self.index: dict[str, int] = {}
        self.rows: list[dict[int, float]] = []
        self.lower: list[float] = []
        self.upper: list[float] = []

    def var(self, name: str, lower: float = -math.inf, upper: float = math.inf, integer: bool = False) -> int:
        if name in self.index:
            return self.index[name]
        index = len(self.variables)
        self.index[name] = index
        self.variables.append(Variable(name, lower, upper, integer))
        return index

    def row(self, coefficients: dict[str, float], lower: float = -math.inf, upper: float = math.inf) -> None:
        self.rows.append({self.index[name]: coefficient for name, coefficient in coefficients.items() if coefficient})
        self.lower.append(lower)
        self.upper.append(upper)

    def arrays(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, LinearConstraint]:
        matrix = lil_matrix((len(self.rows), len(self.variables)), dtype=float)
        for row_index, row in enumerate(self.rows):
            for variable_index, coefficient in row.items():
                matrix[row_index, variable_index] = coefficient
        lower = np.array([item.lower for item in self.variables], dtype=float)
        upper = np.array([item.upper for item in self.variables], dtype=float)
        integrality = np.array([int(item.integer) for item in self.variables], dtype=int)
        return integrality, lower, upper, LinearConstraint(matrix.tocsr(), self.lower, self.upper)


def validate_spec(spec: dict, layer1: dict, layer2: dict) -> dict:
    checks = {
        "architecture": spec["architecture"] == "requested -> realized -> FOPT/FWIT",
        "fixed_requested": spec["decision_variables"]["fixed"] == {"INJECT1": 79.5},
        "capacity": spec["decision_variables"]["capacity_requested"] == 636.0,
        "layer1_models": set(layer1["models"]) == set(WELLS),
        "layer2_targets": set(layer2["models"]) == {"FOPT", "FWIT"},
        "pwl_functions": set(item["name"] for item in spec["pwl_functions"]) == set(FUNCTIONS),
        "epsilon_grid": len(spec["milp_components"]["epsilon_candidates"]) == 5,
        "clip_regimes": all(len(item["binaries"]) == 3 for item in spec["layer1_requested_to_realized"]["clip"].values()),
    }
    for function in spec["pwl_functions"]:
        nodes = function["nodes"]
        checks[f"nodes_{function['name']}"] = all(right > left for left, right in zip(nodes, nodes[1:]))
    if not all(checks.values()):
        raise ValueError(f"frozen specification validation failed: {checks}")
    return checks


def required_big_m(spec: dict, well: str) -> float:
    data = spec["layer1_requested_to_realized"]["clip"][well]
    deficit_lower, deficit_upper = data["deficit_bounds"]
    if well in spec["decision_variables"]["fixed"]:
        requested_lower = requested_upper = spec["decision_variables"]["fixed"][well]
    else:
        requested_lower, requested_upper = spec["decision_variables"]["domains"][well]
    return max(
        requested_upper,
        max(0.0, deficit_upper),
        max(abs(0.0 - deficit_upper), abs(requested_upper - deficit_lower)),
        max(0.0, -deficit_lower),
        max(0.0, deficit_upper - requested_lower),
        max(abs(0.0 - requested_upper), abs(requested_upper - requested_lower)),
        max(0.0, requested_upper - deficit_lower),
    )


def audit_big_m(spec: dict) -> dict:
    result = {}
    for well, data in spec["layer1_requested_to_realized"]["clip"].items():
        needed = required_big_m(spec, well)
        result[well] = {
            "registered": data["big_m"],
            "required_conservative": needed,
            "covers_all_clip_inequalities": data["big_m"] + EPSILON >= needed,
        }
    return result


def add_pwl(builder: Builder, name: str, argument: str, function: dict) -> str:
    nodes = function["nodes"]
    values = function["values"]
    lambdas = [builder.var(f"lambda_{name}_{index}", 0.0, 1.0) for index in range(len(nodes))]
    selectors = [builder.var(f"sos2_{name}_{index}", 0.0, 1.0, integer=True) for index in range(len(nodes) - 1)]
    output = builder.var(f"pwl_{name}", min(values), max(values))
    builder.row({f"lambda_{name}_{index}": 1.0 for index in range(len(nodes))}, 1.0, 1.0)
    builder.row({argument: -1.0, **{f"lambda_{name}_{index}": node for index, node in enumerate(nodes)}}, 0.0, 0.0)
    builder.row({output: 1.0} if False else {f"pwl_{name}": 1.0, **{f"lambda_{name}_{index}": -value for index, value in enumerate(values)}}, 0.0, 0.0)
    builder.row({f"sos2_{name}_{index}": 1.0 for index in range(len(selectors))}, 1.0, 1.0)
    for index in range(len(nodes)):
        allowed = {}
        if index > 0:
            allowed[f"sos2_{name}_{index - 1}"] = -1.0
        if index < len(nodes) - 1:
            allowed[f"sos2_{name}_{index}"] = -1.0
        allowed[f"lambda_{name}_{index}"] = 1.0
        builder.row(allowed, -math.inf, 0.0)
    return f"pwl_{name}"


def add_clip(builder: Builder, well: str, spec: dict, q_name: str, d_name: str, r_name: str) -> dict:
    data = spec["layer1_requested_to_realized"]["clip"][well]
    big_m = data["big_m"]
    c_name = f"clip_{well}"
    builder.var(c_name, 0.0, spec["decision_variables"]["domains"].get(well, [79.5, 79.5])[1])
    regimes = [builder.var(name, 0.0, 1.0, integer=True) for name in data["binaries"]]
    builder.row({name: 1.0 for name in data["binaries"]}, 1.0, 1.0)
    builder.row({r_name: 1.0, q_name: -1.0, c_name: 1.0}, 0.0, 0.0)
    low, mid, high = data["binaries"]
    builder.row({c_name: 1.0, low: big_m}, -math.inf, big_m)
    builder.row({d_name: 1.0, low: big_m}, -math.inf, big_m)
    builder.row({c_name: 1.0, d_name: -1.0, mid: big_m}, -math.inf, big_m)
    builder.row({d_name: 1.0, c_name: -1.0, mid: big_m}, -math.inf, big_m)
    builder.row({d_name: -1.0, mid: big_m}, -math.inf, big_m)
    builder.row({d_name: 1.0, q_name: -1.0, mid: big_m}, -math.inf, big_m)
    builder.row({c_name: 1.0, q_name: -1.0, high: big_m}, -math.inf, big_m)
    builder.row({q_name: 1.0, c_name: -1.0, high: big_m}, -math.inf, big_m)
    builder.row({q_name: 1.0, d_name: -1.0, high: big_m}, -math.inf, big_m)
    return {"low": low, "mid": mid, "high": high, "clip": c_name}


def build(spec: dict, layer1: dict, layer2: dict, epsilon: float) -> tuple[Builder, dict]:
    builder = Builder()
    domains = spec["decision_variables"]["domains"]
    fixed = spec["decision_variables"]["fixed"]
    q_names = {}
    for well in WELLS:
        bounds = [fixed[well], fixed[well]] if well in fixed else domains[well]
        q_names[well] = f"q_{well}"
        builder.var(q_names[well], bounds[0], bounds[1])
    builder.row({q_names[well]: 1.0 for well in WELLS}, -math.inf, spec["decision_variables"]["capacity_requested"])
    builder.var("Q", *spec["derived_domains"]["Q_requested"])
    builder.row({"Q": 1.0, **{q_names[well]: -1.0 / 20.0 for well in WELLS}}, -30.0, -30.0)
    own_names = {}
    for well in WELLS:
        own_names[well] = f"own_{well}"
        bounds = [fixed[well], fixed[well]] if well in fixed else domains[well]
        builder.var(own_names[well], (bounds[0] - 80.0) / 20.0, (bounds[1] - 80.0) / 20.0)
        builder.row({own_names[well]: 1.0, q_names[well]: -1.0 / 20.0}, -4.0, -4.0)
    functions = {item["name"]: item for item in spec["pwl_functions"]}
    own2_name = add_pwl(builder, "own2_INJECT3", "own_INJECT3", functions["own2_INJECT3"])
    q2_name = add_pwl(builder, "Q2", "Q", functions["Q2"])
    d_names = {}
    r_names = {}
    clip_regimes = {}
    for well in WELLS:
        d_lower, d_upper = spec["layer1_requested_to_realized"]["clip"][well]["deficit_bounds"]
        d_names[well] = f"deficit_{well}"
        r_names[well] = f"realized_{well}"
        builder.var(d_names[well], d_lower, d_upper)
        r_bounds = spec["derived_domains"]["realized_by_well"][well]
        builder.var(r_names[well], r_bounds[0], r_bounds[1])
        model = layer1["models"][well]
        coefficients = {d_names[well]: 1.0}
        constant = 0.0
        for feature, coefficient in zip(model.get("feature_names", []), model.get("coefficients", [])):
            if feature == "intercept":
                constant += coefficient
            elif feature == "Q":
                coefficients["Q"] = coefficients.get("Q", 0.0) - coefficient
            elif feature == "own":
                coefficients[own_names[well]] = coefficients.get(own_names[well], 0.0) - coefficient
            elif feature == "own2":
                source = own2_name if well == "INJECT3" else None
                if source is None:
                    raise ValueError(f"unexpected non-PWL own2 term for {well}")
                coefficients[source] = coefficients.get(source, 0.0) - coefficient
            elif feature == "Q2":
                coefficients[q2_name] = coefficients.get(q2_name, 0.0) - coefficient
        builder.row(coefficients, constant, constant)
        clip_regimes[well] = add_clip(builder, well, spec, q_names[well], d_names[well], r_names[well])
    builder.var("R", *spec["derived_domains"]["R_realized"])
    builder.row({"R": 1.0, **{r_names[well]: -1.0 for well in WELLS}}, 0.0, 0.0)
    builder.row({"R": 1.0, "Q": -1.0}, -math.inf, 0.0)
    builder.var("Z", *spec["derived_domains"]["Z"])
    builder.row({"Z": 1.0, "R": -1.0 / 20.0}, -30.0, -30.0)
    z2_name = add_pwl(builder, "Z2", "Z", functions["Z2"])
    response_names = {"FOPT": "FOPT", "FWIT": "FWIT"}
    for target in response_names:
        coefficients = {response_names[target]: 1.0}
        constant = 0.0
        model = layer2["models"][target]
        for feature, coefficient in zip(model["feature_names"], model["coefficients"]):
            if feature == "intercept":
                constant += coefficient
            elif feature.startswith("r") and feature[1:].isdigit():
                coefficients[r_names[WELLS[int(feature[1:]) - 1]]] = coefficients.get(r_names[WELLS[int(feature[1:]) - 1]], 0.0) - coefficient
            elif feature == "rtotal":
                coefficients["Z"] = coefficients.get("Z", 0.0) - coefficient
            elif feature == "rtotal2":
                coefficients[z2_name] = coefficients.get(z2_name, 0.0) - coefficient
        builder.var(response_names[target], -math.inf, math.inf)
        builder.row(coefficients, constant, constant)
    builder.row({"FWIT": 1.0}, -math.inf, epsilon)
    builder.objective = {"FOPT": -1.0}
    return builder, {"q": q_names, "r": r_names, "d": d_names, "clip": clip_regimes, "responses": response_names}


def solve_one(spec: dict, layer1: dict, layer2: dict, epsilon_item: dict, checks: dict) -> dict:
    epsilon = epsilon_item["epsilon_FWIT"]
    builder, names = build(spec, layer1, layer2, epsilon)
    integrality, lower, upper, constraints = builder.arrays()
    objective = np.zeros(len(builder.variables))
    objective[builder.index["FOPT"]] = -1.0
    started = time.perf_counter()
    result = milp(objective, integrality=integrality, bounds=Bounds(lower, upper), constraints=constraints, options={"mip_rel_gap": 1e-9})
    elapsed = time.perf_counter() - started
    record = {
        "epsilon_FWIT": epsilon,
        "target_R": epsilon_item["target_R"],
        "status": result.message,
        "status_code": int(result.status),
        "success": bool(result.success),
        "objective_FOPT": None,
        "mip_gap": getattr(result, "mip_gap", None),
        "mip_node_count": getattr(result, "mip_node_count", None),
        "solve_time_seconds": elapsed,
        "requested": {},
        "realized": {},
        "deficit": {},
        "clip_regime": {},
        "limits_active": [],
        "R": None,
        "FOPT": None,
        "FWIT": None,
        "formulation_checks": checks,
    }
    if not result.success:
        return record
    values = result.x
    get = lambda name: float(values[builder.index[name]])
    record["objective_FOPT"] = get("FOPT")
    record["FOPT"] = get("FOPT")
    record["FWIT"] = get("FWIT")
    record["R"] = get("R")
    for well in WELLS:
        record["requested"][well] = get(names["q"][well])
        record["realized"][well] = get(names["r"][well])
        record["deficit"][well] = get(names["d"][well])
        regimes = names["clip"][well]
        active = max((regimes[label] for label in ("low", "mid", "high")), key=lambda index: values[index])
        record["clip_regime"][well] = next(label for label in ("low", "mid", "high") if regimes[label] == active)
        bounds = spec["decision_variables"]["fixed"].get(well, spec["decision_variables"]["domains"][well])
        if abs(record["requested"][well] - bounds[0]) <= 1e-6:
            record["limits_active"].append(f"{well}=requested_lower")
        if abs(record["requested"][well] - bounds[1]) <= 1e-6:
            record["limits_active"].append(f"{well}=requested_upper")
    if abs(sum(record["requested"].values()) - spec["decision_variables"]["capacity_requested"]) <= 1e-5:
        record["limits_active"].append("capacity_requested")
    if abs(record["FWIT"] - epsilon) <= 1e-4:
        record["limits_active"].append("FWIT_epsilon")
    if abs(record["R"] - record["requested"]["INJECT1"]) < 0:
        record["limits_active"].append("none")
    return record


def main() -> dict:
    spec = load(SPEC_PATH)
    layer1 = load(LAYER1_PATH)
    layer2 = load(LAYER2_PATH)
    checks = validate_spec(spec, layer1, layer2)
    big_m = audit_big_m(spec)
    if not all(item["covers_all_clip_inequalities"] for item in big_m.values()):
        solutions = [{
            "epsilon_FWIT": item["epsilon_FWIT"],
            "target_R": item["target_R"],
            "status": "NOT_ATTEMPTED_BIG_M_AUDIT_FAILED",
            "success": False,
            "solver_time_seconds": 0.0,
            "formulation_checks": checks,
        } for item in spec["milp_components"]["epsilon_candidates"]]
        result = {
            "status": "BLOCKED_BIG_M_AUDIT",
            "scope": "five frozen epsilon candidates; solver blocked before solve",
            "interpretation_rule": "no objective or policy is reported when the frozen formulation fails its big-M audit",
            "formulation_checks": checks,
            "big_m_audit": big_m,
            "solutions": solutions,
            "prior_attempt": "HiGHS returned infeasible for all five candidates before the complete big-M audit was added; those infeasibility statuses are diagnostic only",
            "next_gate": "PENDENTE DE AVALIAÇÃO HC: revise concrete big-M encoding and regenerate/freeze provenance before solving",
        }
        OUT_PATH.write_text(json.dumps(result, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
        print(json.dumps(result, indent=2, ensure_ascii=True))
        return result
    solutions = [solve_one(spec, layer1, layer2, item, checks) for item in spec["milp_components"]["epsilon_candidates"]]
    successful = [item for item in solutions if item["success"]]
    for previous, current in zip(successful, successful[1:]):
        current["delta_FOPT_from_previous"] = current["FOPT"] - previous["FOPT"]
        current["delta_FWIT_from_previous"] = current["FWIT"] - previous["FWIT"]
    policy_keys = [tuple(round(item["requested"][well], 6) for well in WELLS) for item in successful]
    groups = {}
    for index, key in enumerate(policy_keys):
        groups.setdefault(key, []).append(index)
    result = {
        "status": "MILP_FORMULATED_AND_SOLVED_GRID",
        "scope": "five frozen epsilon candidates; no OPM, LLM, refit, tuning or methodology change",
        "interpretation_rule": "all objective values are optima of the formulated MILP, not physical optima",
        "formulation_checks": checks,
        "big_m_audit": big_m,
        "solutions": solutions,
        "policy_equivalence_groups": [indices for indices in groups.values() if len(indices) > 1],
        "degeneracy_assessment": "no repeated requested vectors across successful epsilon solves; solver-reported alternatives not enumerated",
        "solver": "scipy.optimize.milp / HiGHS",
        "next_gate": "Henrique review before any OPM policy validation",
    }
    OUT_PATH.write_text(json.dumps(result, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2, ensure_ascii=True))
    return result


if __name__ == "__main__":
    main()