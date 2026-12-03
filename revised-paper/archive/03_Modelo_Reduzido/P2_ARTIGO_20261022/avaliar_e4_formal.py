#!/usr/bin/env python3
"""Avalia E4 a partir dos artefatos congelados, sem OPM, solver ou refit."""

from __future__ import annotations

import csv
import hashlib
import json
import math
from itertools import combinations
from pathlib import Path


HERE = Path(__file__).resolve().parent
CASES = HERE / "cases_e2"
MATRIX = HERE / "MATRIZ_P2_E1_E2.csv"
LAYER1 = HERE / "P2_CAMADA1_MODELOS.json"
LAYER2 = HERE / "P2_CAMADA2_MODELOS.json"
SPEC = HERE / "P2_PWL_SOS2_MILP_ESPECIFICACAO.json"
PROTOCOL = HERE / "PROTOCOLO_E4_P2_20261022.md"
MANIFEST = HERE / "P2_CONGELAMENTO_MANIFESTO.json"
OUT_JSON = HERE / "P2_E4_RESULTADOS_FORMAL.json"
OUT_MD = HERE / "P2_E4_RELATORIO_FORMAL.md"

WELLS = [f"INJECT{i}" for i in range(1, 9)]
CASES_E4 = [f"P2R{i:02d}" for i in range(1, 9)]
EPS = 1e-8


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def interpolate(nodes: list[float], values: list[float], argument: float) -> float:
    if argument <= nodes[0]:
        return values[0]
    if argument >= nodes[-1]:
        return values[-1]
    for left, right, value_left, value_right in zip(nodes, nodes[1:], values, values[1:]):
        if argument <= right:
            weight = (argument - left) / (right - left)
            return value_left + weight * (value_right - value_left)
    raise AssertionError("unreachable interpolation interval")


def metric(errors: list[float], actual: list[float]) -> dict:
    absolute = [abs(value) for value in errors]
    relative = [abs(error) / abs(value) for error, value in zip(errors, actual) if abs(value) > EPS]
    return {
        "n": len(errors),
        "MAE": sum(absolute) / len(errors),
        "RMSE": math.sqrt(sum(value * value for value in errors) / len(errors)),
        "max_abs": max(absolute),
        "bias": sum(errors) / len(errors),
        "mean_abs_relative": sum(relative) / len(relative),
        "max_abs_relative": max(relative),
    }


def rank_agreement(left: list[float], right: list[float]) -> dict:
    concordant = discordant = ties = 0
    for i, j in combinations(range(len(left)), 2):
        product = (left[i] - left[j]) * (right[i] - right[j])
        if abs(product) <= EPS:
            ties += 1
        elif product > 0:
            concordant += 1
        else:
            discordant += 1
    total = concordant + discordant + ties
    return {
        "pairs": total,
        "concordant": concordant,
        "discordant": discordant,
        "ties": ties,
        "preserved": discordant == 0,
    }


def read_inputs() -> list[dict]:
    matrix = {}
    with MATRIX.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if row["case_id"] in CASES_E4:
                matrix[row["case_id"]] = {well: float(row[well]) for well in WELLS}
    rows = []
    for case_id in CASES_E4:
        metrics = load_json(CASES / case_id / "metrics.json")
        wells = metrics["wells"]
        requested = matrix[case_id]
        realized = {well: float(wells[well]["realized_mean"]) for well in WELLS}
        rows.append({
            "case_id": case_id,
            "requested": requested,
            "realized": realized,
            "FOPT": float(metrics["FOPT_final"]),
            "FWIT": float(metrics["FWIT_final"]),
            "WBHP_max": max(float(wells[well]["WBHP_max"]) for well in WELLS),
            "wells": wells,
        })
    if set(matrix) != set(CASES_E4):
        raise RuntimeError("E4 matrix is incomplete")
    return rows


def requested_features(requested: dict) -> dict:
    q = (sum(requested.values()) - 600.0) / 20.0
    values = {"intercept": 1.0, "Q": q, "Q2": q * q}
    for well in WELLS:
        values["own_" + well] = (requested[well] - 80.0) / 20.0
        values["own2_" + well] = values["own_" + well] ** 2
    return values


def continuous_layer1(requested: dict, model: dict) -> dict:
    values = requested_features(requested)
    realized = {}
    for well in WELLS:
        selected = model["models"][well]
        features = {
            "intercept": 1.0,
            "Q": values["Q"],
            "own": values["own_" + well],
            "own2": values["own2_" + well],
            "Q2": values["Q2"],
        }
        deficit = sum(coefficient * features[name] for name, coefficient in zip(
            selected["feature_names"], selected["coefficients"]))
        deficit = max(0.0, min(requested[well], deficit))
        realized[well] = requested[well] - deficit
    return realized


def pwl_layer1(requested: dict, model: dict, spec: dict) -> dict:
    values = requested_features(requested)
    functions = {item["name"]: item for item in spec["pwl_functions"]}
    values["Q2"] = interpolate(functions["Q2"]["nodes"], functions["Q2"]["values"], values["Q"])
    values["own2_INJECT3"] = interpolate(
        functions["own2_INJECT3"]["nodes"], functions["own2_INJECT3"]["values"], values["own_INJECT3"])
    realized = {}
    for well in WELLS:
        selected = model["models"][well]
        features = {
            "intercept": 1.0,
            "Q": values["Q"],
            "own": values["own_" + well],
            "own2": values["own2_INJECT3"] if well == "INJECT3" else values["own2_" + well],
            "Q2": values["Q2"],
        }
        deficit = sum(coefficient * features[name] for name, coefficient in zip(
            selected["feature_names"], selected["coefficients"]))
        deficit = max(0.0, min(requested[well], deficit))
        realized[well] = requested[well] - deficit
    return realized


def layer2_response(realized: dict, model: dict, target: str) -> float:
    selected = model["models"][target]
    total = (sum(realized.values()) - 600.0) / 20.0
    values = {"intercept": 1.0, "rtotal": total, "rtotal2": total * total}
    for index, well in enumerate(WELLS, 1):
        values[f"r{index}"] = (realized[well] - 80.0) / 20.0
        values[f"r2_{index}"] = values[f"r{index}"] ** 2
    return sum(coefficient * values[name] for name, coefficient in zip(
        selected["feature_names"], selected["coefficients"]))


def pwl_response(realized: dict, model: dict, spec: dict, target: str) -> float:
    selected = model["models"][target]
    total = (sum(realized.values()) - 600.0) / 20.0
    values = {"intercept": 1.0, "rtotal": total}
    for index, well in enumerate(WELLS, 1):
        values[f"r{index}"] = (realized[well] - 80.0) / 20.0
    if "rtotal2" in selected["feature_names"]:
        function = next(item for item in spec["pwl_functions"] if item["name"] == "Z2")
        values["rtotal2"] = interpolate(function["nodes"], function["values"], total)
    return sum(coefficient * values[name] for name, coefficient in zip(
        selected["feature_names"], selected["coefficients"]))


def main() -> None:
    model1 = load_json(LAYER1)
    model2 = load_json(LAYER2)
    spec = load_json(SPEC)
    requested_domains = dict(spec["decision_variables"]["domains"])
    requested_domains.update({well: [value, value] for well, value in spec["decision_variables"]["fixed"].items()})
    rows = read_inputs()
    records = []
    for row in rows:
        continuous_realized = continuous_layer1(row["requested"], model1)
        pwl_realized = pwl_layer1(row["requested"], model1, spec)
        functions = {item["name"]: item for item in spec["pwl_functions"]}
        requested_values = requested_features(row["requested"])
        pwl_args_within = (
            functions["Q2"]["nodes"][0] - EPS <= requested_values["Q"] <= functions["Q2"]["nodes"][-1] + EPS
            and functions["own2_INJECT3"]["nodes"][0] - EPS <= requested_values["own_INJECT3"] <= functions["own2_INJECT3"]["nodes"][-1] + EPS
            and functions["Z2"]["nodes"][0] - EPS <= (sum(pwl_realized.values()) - 600.0) / 20.0 <= functions["Z2"]["nodes"][-1] + EPS
        )
        continuous = {target: layer2_response(continuous_realized, model2, target) for target in ("FOPT", "FWIT")}
        continuous_at_pwl_realized = {target: layer2_response(pwl_realized, model2, target) for target in ("FOPT", "FWIT")}
        pwl = {target: pwl_response(pwl_realized, model2, spec, target) for target in ("FOPT", "FWIT")}
        records.append({
            "case_id": row["case_id"], "requested": row["requested"], "realized_opm": row["realized"],
            "realized_hat": continuous_realized, "realized_pwl": pwl_realized,
            "observed": {target: row[target] for target in ("FOPT", "FWIT")},
            "continuous": continuous, "continuous_at_pwl_realized": continuous_at_pwl_realized,
            "pwl": pwl, "WBHP_max": row["WBHP_max"],
            "domain": {
                "requested_within": all(requested_domains[well][0] - EPS <= row["requested"][well] <= requested_domains[well][1] + EPS for well in WELLS),
                "realized_opm_within": all(0.0 - EPS <= row["realized"][well] <= row["requested"][well] + EPS for well in WELLS),
                "realized_hat_within": all(0.0 - EPS <= continuous_realized[well] <= row["requested"][well] + EPS for well in WELLS),
                "pwl_args_within": pwl_args_within,
                "capacity_requested": sum(row["requested"].values()) <= spec["decision_variables"]["capacity_requested"] + EPS,
                "R_opm_sum_error": sum(row["realized"].values()) - sum(row["realized"][well] for well in WELLS),
                "R_hat_sum_error": sum(continuous_realized.values()) - sum(continuous_realized[well] for well in WELLS),
            },
        })

    aggregate = {}
    aggregate["Layer1"] = {"wells": {}, "R": {}}
    for well in WELLS:
        observed = [record["realized_opm"][well] for record in records]
        continuous = [record["realized_hat"][well] for record in records]
        pwl = [record["realized_pwl"][well] for record in records]
        aggregate["Layer1"]["wells"][well] = {
            "continuous_vs_opm": metric([a - b for a, b in zip(observed, continuous)], observed),
            "pwl_vs_continuous": metric([a - b for a, b in zip(continuous, pwl)], continuous),
        }
    observed = [sum(record["realized_opm"].values()) for record in records]
    continuous = [sum(record["realized_hat"].values()) for record in records]
    pwl = [sum(record["realized_pwl"].values()) for record in records]
    aggregate["Layer1"]["R"] = {
        "continuous_vs_opm": metric([a - b for a, b in zip(observed, continuous)], observed),
        "pwl_vs_continuous": metric([a - b for a, b in zip(continuous, pwl)], continuous),
    }
    for target in ("FOPT", "FWIT"):
        observed = [record["observed"][target] for record in records]
        continuous_chain = [record["continuous"][target] for record in records]
        continuous = [record["continuous_at_pwl_realized"][target] for record in records]
        pwl = [record["pwl"][target] for record in records]
        aggregate[target] = {
            "continuous_vs_opm": metric([a - b for a, b in zip(observed, continuous_chain)], observed),
            "pwl_vs_continuous": metric([a - b for a, b in zip(continuous, pwl)], continuous),
            "ordering": {
                "continuous_vs_opm": rank_agreement(observed, continuous),
                "pwl_vs_continuous": rank_agreement(continuous, pwl),
            },
        }

    criteria = {
        "domain_clip": all(all(record["domain"][key] for key in ("requested_within", "realized_opm_within", "realized_hat_within")) for record in records),
        "extrapolation": all(record["domain"]["pwl_args_within"] for record in records),
        "R_coherence": all(abs(record["domain"][key]) <= 1e-6 for record in records for key in ("R_opm_sum_error", "R_hat_sum_error")),
        "capacity_requested": all(record["domain"]["capacity_requested"] for record in records),
        "continuous_FOPT": aggregate["FOPT"]["continuous_vs_opm"]["RMSE"] <= 2000 and aggregate["FOPT"]["continuous_vs_opm"]["max_abs"] <= 5000,
        "continuous_FWIT": aggregate["FWIT"]["continuous_vs_opm"]["RMSE"] <= 12000 and aggregate["FWIT"]["continuous_vs_opm"]["max_abs"] <= 30000,
        "PWL_FOPT": aggregate["FOPT"]["pwl_vs_continuous"]["max_abs"] <= 15,
        "PWL_FWIT": aggregate["FWIT"]["pwl_vs_continuous"]["max_abs"] <= 1000,
        "WBHP": all(record["WBHP_max"] <= 420.0 + EPS for record in records),
    }
    result = {
        "status": "E4_EXECUTED_FORMALLY_WITHOUT_POLICY_OPM",
        "scope": "P2R01-P2R08 only; existing OPM outputs; no OPM, solver, refit, tuning or LLM",
        "cases": records, "aggregate": aggregate,
        "violations": {"WBHP_over_420_bar": sum(record["WBHP_max"] > 420.0 + EPS for record in records)},
        "criteria": {name: {"status": "PASS" if value else "FAIL"} for name, value in criteria.items()},
        "policy_comparison": {"status": "BLOCKED", "reason": "No frozen MILP policy was solved and no new OPM policy execution is authorized by this evaluator."},
        "overall": "PASS_WITH_BLOCKED_POLICY_LAYER" if all(criteria.values()) else "FAIL",
        "provenance": {str(path.name): sha256(path) for path in (PROTOCOL, MATRIX, LAYER1, LAYER2, SPEC, MANIFEST)},
    }
    OUT_JSON.write_text(json.dumps(result, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
    lines = ["# P2 E4 — relatório formal", "", f"**Status:** {result['overall']}", "", "A comparação de política otimizada permanece BLOCKED por ausência de MILP resolvido e de execução OPM nova.", "", "## Critérios congelados", "", "| Critério | Status |", "|---|---|"]
    lines.extend(f"| {name} | {value['status']} |" for name, value in result["criteria"].items())
    lines.extend(["", "## Camada 1", "", "| Escopo | Comparação | MAE | RMSE | Máx. abs. | Bias | Erro relativo máx. |", "|---|---|---:|---:|---:|---:|---:|"])
    for scope in ["R"]:
        for layer, values in aggregate["Layer1"][scope].items():
            lines.append(f"| {scope} | {layer} | {values['MAE']:.6f} | {values['RMSE']:.6f} | {values['max_abs']:.6f} | {values['bias']:.6f} | {values['max_abs_relative']:.8f} |")
    lines.extend(["", "## Camada 2 e cadeia completa", "", "| Resposta | Camada | MAE | RMSE | Máx. abs. | Bias | Erro relativo máx. |", "|---|---|---:|---:|---:|---:|---:|"])
    for target in ("FOPT", "FWIT"):
        for layer, values in aggregate[target].items():
            if layer == "ordering":
                continue
            lines.append(f"| {target} | {layer} | {values['MAE']:.6f} | {values['RMSE']:.6f} | {values['max_abs']:.6f} | {values['bias']:.6f} | {values['max_abs_relative']:.8f} |")
    lines.extend(["", "## Ordenação", ""])
    for target in ("FOPT", "FWIT"):
        for comparison, values in aggregate[target]["ordering"].items():
            lines.append(f"- {target} `{comparison}`: {'PASS' if values['preserved'] else 'FAIL'}; discordantes={values['discordant']}, empates={values['ties']}")
    lines.extend(["", "## Proveniência", ""])
    lines.extend(f"- `{name}`: `{digest}`" for name, digest in result["provenance"].items())
    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({"status": result["overall"], "json": str(OUT_JSON), "markdown": str(OUT_MD)}, indent=2))


if __name__ == "__main__":
    main()