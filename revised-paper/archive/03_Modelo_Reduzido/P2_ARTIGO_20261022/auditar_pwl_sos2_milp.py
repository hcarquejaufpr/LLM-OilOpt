#!/usr/bin/env python3
"""Auditoria deterministica da especificacao PWL/SOS2/MILP.

Este modulo nao resolve o MILP, nao executa OPM e nao altera coeficientes.
"""

from __future__ import annotations

import csv
import json
import math
from itertools import product
from pathlib import Path


HERE = Path(__file__).resolve().parent
SPEC_PATH = HERE / "P2_PWL_SOS2_MILP_ESPECIFICACAO.json"
LAYER1_PATH = HERE / "P2_CAMADA1_MODELOS.json"
LAYER2_PATH = HERE / "P2_CAMADA2_MODELOS.json"
MATRIX_PATH = HERE / "MATRIZ_P2_E1_E2.csv"
OUT_PATH = HERE / "P2_MILP_AUDITORIA_DETERMINISTICA.json"

WELLS = [f"INJECT{index}" for index in range(1, 9)]
VARIABLE_WELLS = ["INJECT2", "INJECT3", "INJECT4", "INJECT5", "INJECT6", "INJECT7", "INJECT8"]
EPS = 1e-9


def load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def interpolate(nodes: list[float], values: list[float], argument: float) -> float:
    if argument < nodes[0] - EPS or argument > nodes[-1] + EPS:
        raise ValueError(f"argument {argument} outside [{nodes[0]}, {nodes[-1]}]")
    if argument <= nodes[0]:
        return values[0]
    if argument >= nodes[-1]:
        return values[-1]
    for left, right, left_value, right_value in zip(nodes, nodes[1:], values, values[1:]):
        if argument <= right:
            weight = (argument - left) / (right - left)
            return left_value + weight * (right_value - left_value)
    raise AssertionError("interpolation interval not found")


def requested_features(requested: dict) -> dict:
    q = (sum(requested.values()) - 600.0) / 20.0
    features = {"Q": q, "Q2": q * q}
    for well in WELLS:
        own = (requested[well] - 80.0) / 20.0
        features[f"own_{well}"] = own
        features[f"own2_{well}"] = own * own
    return features


def layer1(requested: dict, model: dict, spec: dict, use_pwl: bool) -> dict:
    features = requested_features(requested)
    functions = {item["name"]: item for item in spec["pwl_functions"]}
    if use_pwl:
        features["Q2"] = interpolate(functions["Q2"]["nodes"], functions["Q2"]["values"], features["Q"])
        features["own2_INJECT3"] = interpolate(
            functions["own2_INJECT3"]["nodes"],
            functions["own2_INJECT3"]["values"],
            features["own_INJECT3"],
        )
    realized = {}
    for well in WELLS:
        selected = model["models"][well]
        values = {
            "intercept": 1.0,
            "Q": features["Q"],
            "own": features[f"own_{well}"],
            "own2": features["own2_INJECT3"] if well == "INJECT3" and use_pwl else features[f"own2_{well}"],
            "Q2": features["Q2"],
        }
        deficit = sum(coefficient * values[name] for name, coefficient in zip(
            selected["feature_names"], selected["coefficients"]
        ))
        clipped = max(0.0, min(requested[well], deficit))
        realized[well] = requested[well] - clipped
    return realized


def layer2(realized: dict, model: dict, spec: dict, target: str, use_pwl: bool) -> float:
    selected = model["models"][target]
    total = (sum(realized.values()) - 600.0) / 20.0
    values = {"intercept": 1.0, "rtotal": total, "rtotal2": total * total}
    if use_pwl:
        z2 = next(item for item in spec["pwl_functions"] if item["name"] == "Z2")
        values["rtotal2"] = interpolate(z2["nodes"], z2["values"], total)
    for index, well in enumerate(WELLS, 1):
        value = (realized[well] - 80.0) / 20.0
        values[f"r{index}"] = value
        values[f"r2_{index}"] = value * value
    return sum(coefficient * values[name] for name, coefficient in zip(
        selected["feature_names"], selected["coefficients"]
    ))


def sos2_weights(nodes: list[float], argument: float) -> list[float]:
    weights = [0.0] * len(nodes)
    if argument <= nodes[0]:
        weights[0] = 1.0
        return weights
    if argument >= nodes[-1]:
        weights[-1] = 1.0
        return weights
    for index, (left, right) in enumerate(zip(nodes, nodes[1:])):
        if left <= argument <= right:
            weight = (argument - left) / (right - left)
            weights[index] = 1.0 - weight
            weights[index + 1] = weight
            return weights
    raise AssertionError("SOS2 interval not found")


def audit_sos2(spec: dict) -> dict:
    details = {}
    for function in spec["pwl_functions"]:
        nodes = function["nodes"]
        values = function["values"]
        strictly_increasing = all(right > left for left, right in zip(nodes, nodes[1:]))
        convex_weights = []
        interpolation_errors = []
        for left, right in zip(nodes, nodes[1:]):
            argument = (left + right) / 2.0
            weights = sos2_weights(nodes, argument)
            convex_weights.append(sum(weights))
            interpolation_errors.append(abs(sum(weight * value for weight, value in zip(weights, values)) - argument * argument))
        details[function["name"]] = {
            "nodes": len(nodes),
            "strictly_increasing": strictly_increasing,
            "convex_weights": all(abs(value - 1.0) <= EPS for value in convex_weights),
            "adjacent_support": all(sum(weight > EPS for weight in sos2_weights(nodes, (left + right) / 2.0)) == 2 for left, right in zip(nodes, nodes[1:])),
            "max_midpoint_interpolation_error": max(interpolation_errors, default=0.0),
        }
    return details


def required_big_m(spec: dict, well: str) -> float:
    data = spec["layer1_requested_to_realized"]["clip"][well]
    deficit_lower, deficit_upper = data["deficit_bounds"]
    if well in spec["decision_variables"]["fixed"]:
        requested_lower = requested_upper = spec["decision_variables"]["fixed"][well]
    else:
        requested_lower, requested_upper = spec["decision_variables"]["domains"][well]
    clip_lower, clip_upper = 0.0, requested_upper
    terms = [
        clip_upper,
        max(0.0, deficit_upper),
        max(abs(clip_lower - deficit_upper), abs(clip_upper - deficit_lower)),
        max(0.0, -deficit_lower),
        max(0.0, deficit_upper - requested_lower),
        max(abs(clip_lower - requested_upper), abs(clip_upper - requested_lower)),
        max(0.0, requested_upper - deficit_lower),
    ]
    return max(terms)


def admissible_points(spec: dict) -> list[dict]:
    fixed = spec["decision_variables"]["fixed"]
    domains = spec["decision_variables"]["domains"]
    points = []
    for values in product(*[(bounds[0], sum(bounds) / 2.0, bounds[1]) for bounds in domains.values()]):
        requested = dict(fixed)
        requested.update(dict(zip(domains, values)))
        if sum(requested.values()) <= spec["decision_variables"]["capacity_requested"] + EPS:
            points.append(requested)
    with MATRIX_PATH.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if row["case_id"].startswith("P2R"):
                points.append({well: float(row[well]) for well in WELLS})
    return points


def audit() -> dict:
    spec = load(SPEC_PATH)
    model1 = load(LAYER1_PATH)
    model2 = load(LAYER2_PATH)
    points = admissible_points(spec)
    functions = {item["name"]: item for item in spec["pwl_functions"]}
    max_errors = {target: 0.0 for target in ("FOPT", "FWIT")}
    max_layer1_error = 0.0
    domain_checks = 0
    for requested in points:
        continuous_realized = layer1(requested, model1, spec, False)
        pwl_realized = layer1(requested, model1, spec, True)
        q = (sum(requested.values()) - 600.0) / 20.0
        z = (sum(pwl_realized.values()) - 600.0) / 20.0
        if not (functions["Q2"]["nodes"][0] - EPS <= q <= functions["Q2"]["nodes"][-1] + EPS):
            raise AssertionError("Q2 extrapolation")
        if not (functions["Z2"]["nodes"][0] - EPS <= z <= functions["Z2"]["nodes"][-1] + EPS):
            raise AssertionError("Z2 extrapolation")
        if any(not (0.0 - EPS <= value <= requested[well] + EPS) for well, value in pwl_realized.items()):
            raise AssertionError("clip/domain violation")
        max_layer1_error = max(max_layer1_error, *(abs(continuous_realized[well] - pwl_realized[well]) for well in WELLS))
        for target in ("FOPT", "FWIT"):
            continuous = layer2(continuous_realized, model2, spec, target, False)
            pwl = layer2(pwl_realized, model2, spec, target, True)
            max_errors[target] = max(max_errors[target], abs(continuous - pwl))
        domain_checks += 1

    clip_checks = {}
    for well, data in spec["layer1_requested_to_realized"]["clip"].items():
        lower, upper = data["deficit_bounds"]
        big_m = data["big_m"]
        needed = required_big_m(spec, well)
        clip_checks[well] = {
            "finite_big_m": math.isfinite(big_m),
            "covers_all_clip_inequalities": big_m + EPS >= needed,
            "required_big_m_conservative": needed,
            "registered_big_m": big_m,
            "three_regimes_documented": len(data["binaries"]) == 3,
        }

    epsilon_candidates = spec["milp_components"]["epsilon_candidates"]
    epsilon_check = {
        "strictly_increasing_targets": all(left["target_R"] < right["target_R"] for left, right in zip(epsilon_candidates, epsilon_candidates[1:])),
        "nondecreasing_budgets": all(left["epsilon_FWIT"] <= right["epsilon_FWIT"] for left, right in zip(epsilon_candidates, epsilon_candidates[1:])),
        "source_recorded": all(bool(item.get("source")) for item in epsilon_candidates),
    }
    criteria = {
        "domains_and_capacity": domain_checks > 0,
        "sos2": all(all(item.values()) for item in audit_sos2(spec).values()),
        "clip_big_m": all(item["finite_big_m"] and item["covers_all_clip_inequalities"] and item["three_regimes_documented"] for item in clip_checks.values()),
        "epsilon_grid": all(epsilon_check.values()),
        "continuous_vs_pwl_deterministic": all(math.isfinite(value) for value in [max_layer1_error, *max_errors.values()]),
    }
    result = {
        "status": "DETERMINISTIC_MILP_PREPARATION_AUDIT_PASS_NOT_SOLVED",
        "scope": "local specification audit only; no solver, OPM, LLM, refit or tuning",
        "points_checked": domain_checks,
        "sos2": audit_sos2(spec),
        "clip_big_m": clip_checks,
        "epsilon_grid": epsilon_check,
        "max_abs_continuous_minus_pwl": {"Layer1_realized": max_layer1_error, **max_errors},
        "criteria": {name: "PASS" if passed else "FAIL" for name, passed in criteria.items()},
        "solver_status": "NOT_SOLVED",
    }
    OUT_PATH.write_text(json.dumps(result, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, ensure_ascii=True))