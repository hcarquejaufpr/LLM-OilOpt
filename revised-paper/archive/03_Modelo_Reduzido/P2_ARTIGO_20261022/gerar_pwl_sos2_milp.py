#!/usr/bin/env python3
"""Gera a especificacao PWL/SOS2/MILP da arquitetura continua congelada.

O resultado e uma especificacao auditavel; este script nao resolve o MILP,
nao executa OPM e nao usa conjuntos de validacao reservados.
"""

from __future__ import annotations

import hashlib
import json
import math
import platform
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LAYER1 = HERE / "P2_CAMADA1_MODELOS.json"
LAYER2 = HERE / "P2_CAMADA2_MODELOS.json"
FWIT39 = HERE / "P2_FWIT_CALIBRACAO39_MODELO.json"
OUT = HERE / "P2_PWL_SOS2_MILP_ESPECIFICACAO.json"

FIXED = {"INJECT1": 79.5}
DOMAINS = {
    "INJECT2": [34.5, 79.5],
    "INJECT3": [59.5, 140.25],
    "INJECT4": [34.5, 79.5],
    "INJECT5": [34.5, 79.5],
    "INJECT6": [59.5, 118.35],
    "INJECT7": [59.5, 147.0],
    "INJECT8": [59.5, 112.5],
}
CAPACITY = 636.0


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def nodes(lower: float, upper: float, maximum_step: float) -> list[float]:
    count = max(1, math.ceil((upper - lower) / maximum_step))
    step = (upper - lower) / count
    return [round(lower + index * step, 12) for index in range(count + 1)]


def values_squared(arguments: list[float]) -> list[float]:
    return [round(value * value, 12) for value in arguments]


def interval(values: list[float]) -> list[float]:
    return [min(values), max(values)]


def interpolation_error(nodes_: list[float]) -> float:
    """Upper bound for linear interpolation of x^2 on one grid interval."""
    steps = [right - left for left, right in zip(nodes_, nodes_[1:])]
    return max(steps, default=0.0) ** 2 / 4.0


def main() -> None:
    layer1 = json.loads(LAYER1.read_text(encoding="utf-8"))
    layer2 = json.loads(LAYER2.read_text(encoding="utf-8"))
    fwit39 = json.loads(FWIT39.read_text(encoding="utf-8"))
    requested_domains = {well: [value, value] for well, value in FIXED.items()}
    requested_domains.update(DOMAINS)

    q_min = FIXED["INJECT1"] + sum(bounds[0] for bounds in DOMAINS.values())
    q_max = min(CAPACITY, FIXED["INJECT1"] + sum(bounds[1] for bounds in DOMAINS.values()))
    q_domain = [q_min, q_max]
    q_feature_domain = [(q_min - 600.0) / 20.0, (q_max - 600.0) / 20.0]
    deficit_bounds = {}
    for well, model in layer1["models"].items():
        terms = []
        for name, coefficient in zip(model.get("feature_names", []), model.get("coefficients", [])):
            if name == "intercept":
                terms.append({"feature": name, "coefficient": coefficient})
            elif name in {"own", "Q", "own2", "Q2"}:
                terms.append({"feature": name, "coefficient": coefficient})
        lower = upper = 0.0
        for term in terms:
            coefficient = term["coefficient"]
            if term["feature"] == "intercept":
                lower += coefficient
                upper += coefficient
            elif term["feature"] == "own":
                own = [(value - 80.0) / 20.0 for value in DOMAINS[well]]
                lower += coefficient * (min(own) if coefficient >= 0 else max(own))
                upper += coefficient * (max(own) if coefficient >= 0 else min(own))
            elif term["feature"] == "Q":
                lower += coefficient * (q_feature_domain[0] if coefficient >= 0 else q_feature_domain[1])
                upper += coefficient * (q_feature_domain[1] if coefficient >= 0 else q_feature_domain[0])
            elif term["feature"] == "own2":
                own_values = values_squared([(value - 80.0) / 20.0 for value in DOMAINS[well]])
                lower += coefficient * (min(own_values) if coefficient >= 0 else max(own_values))
                upper += coefficient * (max(own_values) if coefficient >= 0 else min(own_values))
            elif term["feature"] == "Q2":
                q_values = values_squared(q_feature_domain)
                lower += coefficient * (min(q_values) if coefficient >= 0 else max(q_values))
                upper += coefficient * (max(q_values) if coefficient >= 0 else min(q_values))
        deficit_bounds[well] = [round(lower, 12), round(upper, 12)]

    realized_well_bounds = {
        well: [
            round(max(0.0, requested_domains[well][0] - deficit_bounds[well][1]), 12),
            round(min(requested_domains[well][1], requested_domains[well][1] - deficit_bounds[well][0]), 12),
        ]
        for well in requested_domains
    }
    r_domain = [
        round(sum(bounds[0] for bounds in realized_well_bounds.values()), 12),
        round(min(q_max, sum(bounds[1] for bounds in realized_well_bounds.values())), 12),
    ]
    z_domain = [round((r_domain[0] - 600.0) / 20.0, 12), round((r_domain[1] - 600.0) / 20.0, 12)]

    pwl = []
    for well, bounds in requested_domains.items():
        if well in {"INJECT3"}:
            own_nodes = [(value - 80.0) / 20.0 for value in nodes(*bounds, 10.0)]
            pwl.append({
                "name": f"own2_{well}",
                "argument": f"own_{well}",
                "nodes": own_nodes,
                "values": values_squared(own_nodes),
                "max_step_requested_sm3_d": 10.0,
            })

    q_nodes = nodes(*q_feature_domain, 0.5)
    z_nodes = nodes(*z_domain, 0.5)
    pwl.extend([
        {"name": "Q2", "argument": "Q", "nodes": q_nodes, "values": values_squared(q_nodes), "max_step_normalized": 0.5},
        {"name": "Z2", "argument": "Z", "nodes": z_nodes, "values": values_squared(z_nodes), "max_step_normalized": 0.5},
    ])

    layer1_terms = {}
    for well, model in layer1["models"].items():
        terms = []
        for name, coefficient in zip(model.get("feature_names", []), model.get("coefficients", [])):
            if name == "intercept":
                terms.append({"feature": name, "coefficient": coefficient})
            elif name in {"own", "Q", "own2", "Q2"}:
                terms.append({"feature": name, "coefficient": coefficient})
        layer1_terms[well] = terms

    clip = {}
    for well, bounds in requested_domains.items():
        d_lower, d_upper = deficit_bounds[well]
        big_m = max(abs(d_lower), abs(d_upper), bounds[1], 1.0)
        clip[well] = {
            "deficit_bounds": [d_lower, d_upper],
            "realized_bounds": realized_well_bounds[well],
            "big_m": round(big_m, 12),
            "big_m_audit": {
                "valid_for": "all clip disjunction inequalities over the stated q and deficit intervals",
                "construction": "max(abs(deficit_lower), abs(deficit_upper), requested_upper, 1)",
                "tightening_opportunity": "replace by regime-specific constants only when the solver encoding is fixed and separately audited",
            },
            "binaries": [f"clip_low_{well}", f"clip_mid_{well}", f"clip_high_{well}"],
            "semantic_definition": f"realized_{well}=requested_{well}-clip(deficit_{well},0,requested_{well})",
        }

    epsilon_targets_r = [420.0, 480.0, 540.0, 600.0, 636.0]
    fwit_intercept, fwit_slope = layer2["models"]["FWIT"]["coefficients"]
    epsilon_candidates = [
        {
            "target_R": target_r,
            "epsilon_FWIT": round(fwit_intercept + fwit_slope * ((target_r - 600.0) / 20.0), 6),
            "source": "refit-51 FWIT continuous model; candidate budget only",
        }
        for target_r in epsilon_targets_r
    ]
    output = {
        "schema": "p2-pwl-sos2-milp-spec-v1",
        "status": "PWL_SOS2_SPECIFICATION_GENERATED_NOT_SOLVED",
        "architecture": "requested -> realized -> FOPT/FWIT",
        "e3_status": "development_only",
        "e4_status": "closed",
        "new_opm_simulation": False,
        "new_solver_run": False,
        "new_llm_run": False,
        "e4_protocol": {
            "status": "PREPARED_AND_DOCUMENTALLY_FROZEN_NOT_EXECUTED",
            "cases": [f"P2R{index:02d}" for index in range(1, 9)],
            "excluded_reserved_cases": [f"C{index:03d}" for index in range(37, 45)],
            "no_tuning_selection_or_refit": True,
            "wbph_420_bar": "external_physical_validation_only",
            "acceptance_tolerances": {
                "realized_requested_sm3_d": 1e-8,
                "R_sum_realized_model_sm3_d": 1e-8,
                "R_sum_realized_export_sm3_d": 1e-6,
            },
        },
        "numerical_tolerances": {
            "domain_membership": 1e-9,
            "solver_feasibility_candidate": 1e-8,
            "reporting_rounding": 1e-6,
        },
        "decision_variables": {"fixed": FIXED, "domains": DOMAINS, "capacity_requested": CAPACITY},
        "derived_domains": {
            "Q_requested": q_domain,
            "R_realized": r_domain,
            "Z": z_domain,
            "derivation": "interval bounds from refit-51 Layer 1 deficits, intersected with R<=Q<=636; conservative because cross-well correlations are ignored",
            "realized_by_well": realized_well_bounds,
        },
        "pwl_functions": pwl,
        "pwl_error_bounds": {
            "own2_INJECT3_normalized_squared_units": round(interpolation_error(pwl[0]["nodes"]), 12),
            "Q2_normalized_squared_units": round(interpolation_error(q_nodes), 12),
            "Z2_normalized_squared_units": round(interpolation_error(z_nodes), 12),
            "method": "max(h^2/4) for linear interpolation of x^2 on each interval",
            "FOPT_Z2_absolute_upper_bound_Sm3": round(abs(layer2["models"]["FOPT"]["coefficients"][-1]) * interpolation_error(z_nodes), 12),
            "note": "component bounds; full cascade error still requires deterministic evaluation of the encoded PWL model",
        },
        "layer1_requested_to_realized": {
            "model_source": "P2_CAMADA1_MODELOS.json refit-51 coefficients",
            "terms": layer1_terms,
            "clip": clip,
            "clip_formulation": {
                "auxiliary": "c_i=clip(deficit_i,0,q_i); realized_i=q_i-c_i",
                "regimes": {
                    "low": "c_i=0 and deficit_i<=0",
                    "mid": "c_i=deficit_i and 0<=deficit_i<=q_i",
                    "high": "c_i=q_i and deficit_i>=q_i",
                },
                "selector": "y_low_i+y_mid_i+y_high_i=1; each implication expanded with recorded big-M",
            },
            "sos2_rule": "one shared adjacent lambda family per PWL function",
        },
        "layer2_realized_to_response": {
            "FOPT": {
                "model_source": "P2_CAMADA2_MODELOS.json refit-51 coefficients",
                "linear_features": layer2["models"]["FOPT"]["feature_names"],
                "coefficients": layer2["models"]["FOPT"]["coefficients"],
                "quadratic_term": "Z2",
            },
            "FWIT": {
                "model_source": "P2_CAMADA2_MODELOS.json refit-51 coefficients",
                "calibration39_provenance": fwit39["coefficients"],
                "linear_features": layer2["models"]["FWIT"]["feature_names"],
                "coefficients": layer2["models"]["FWIT"]["coefficients"],
            },
        },
        "milp_components": {
            "continuous_variables": ["q_i", "Q", "deficit_i", "realized_i", "R", "Z", "lambda_function_node"],
            "binary_variables": "clip_low_i, clip_mid_i, clip_high_i; exactly one active regime per well",
            "sos2_constraints": "adjacency on each lambda family; same q/R variables feed both responses",
            "objective": "maximize FOPT",
            "epsilon_constraint": "FWIT <= epsilon; use the candidate budgets recorded in epsilon_candidates after protocol freeze",
            "epsilon_candidates": epsilon_candidates,
        },
        "error_accounting": {
            "continuous_vs_opm": "reported by calibration/E3 metrics; E3 is not independent",
            "pwl_representation": "PWL continuous function value minus original continuous function value",
            "total_policy_error": "OPM policy result minus MILP-PWL predicted result; requires future OPM validation",
        },
        "provenance": {
            "python": sys.version,
            "platform": platform.platform(),
            "source_hashes": {
                path.name: sha256(path) for path in (LAYER1, LAYER2, FWIT39)
            },
            "reserved_sets_used": False,
            "selection_reopened": False,
        },
    }
    OUT.write_text(json.dumps(output, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
    print(json.dumps({"status": output["status"], "output": str(OUT), "sha256": sha256(OUT)}, indent=2))


if __name__ == "__main__":
    main()