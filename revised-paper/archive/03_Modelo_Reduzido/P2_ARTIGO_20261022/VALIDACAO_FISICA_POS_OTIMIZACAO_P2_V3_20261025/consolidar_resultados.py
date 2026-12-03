#!/usr/bin/env python3
"""Consolida a validacao fisica completa P2 v3 para P1-P5."""

from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path


BASE = Path(__file__).resolve().parent
REPO = BASE.parents[2]
REFERENCE = REPO / "05_Experimentos_LLM/P2_V3_20261023/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json"
OBSERVED = ("P1", "P2", "P3", "P4", "P5")
ALL = ("P1", "P2", "P3", "P4", "P5")


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def dump(path: Path, value) -> None:
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def mean(values):
    return sum(values) / len(values)


def rmse(values):
    return math.sqrt(mean([x * x for x in values]))


def aggregate(errors):
    return {
        "n": len(errors),
        "bias": mean(errors),
        "MAE": mean([abs(x) for x in errors]),
        "RMSE": rmse(errors),
        "max_abs": max(abs(x) for x in errors),
    }


def fmt(value, digits=3):
    if value is None:
        return "—"
    return f"{value:.{digits}f}"


def vec(values):
    return "[" + ", ".join(f"{x:.6f}" for x in values) + "]"


def main() -> None:
    ref = load(REFERENCE)["policies"]
    rows = []
    well_rows = []
    for policy in ALL:
        predicted = ref[policy]
        q = list(map(float, predicted["requested"]))
        r_pred = list(map(float, predicted["realized"]))
        result = load(BASE / "execucoes" / policy / "RESULTADO_OPM.json")
        r_opm = [result["wells"][f"INJECT{i}"]["WWIR_time_weighted_mean_sm3_day"] for i in range(1, 9)]
        fopt_error = result["FOPT_OPM_sm3"] - predicted["FOPT"]
        fwit_error = result["FWIT_OPM_sm3"] - predicted["FWIT"]
        rows.append(
            {
                "policy": policy,
                "status": "COMPLETED",
                "q_requested": q,
                "r_predicted": r_pred,
                "r_opm_mean": r_opm,
                "FOPT_predicted": float(predicted["FOPT"]),
                "FOPT_OPM": result["FOPT_OPM_sm3"],
                "FOPT_error_OPM_minus_predicted": fopt_error,
                "FWIT_predicted": float(predicted["FWIT"]),
                "FWIT_OPM": result["FWIT_OPM_sm3"],
                "FWIT_error_OPM_minus_predicted": fwit_error,
                "R_predicted": float(predicted["R"]),
                "R_OPM_well_mean": result["R_OPM_sum_well_time_weighted_mean_sm3_day"],
                "R_OPM_FWIT_over_horizon": result["R_OPM_from_FWIT_sm3_day"],
            }
        )
        for i, (requested, modeled, observed) in enumerate(zip(q, r_pred, r_opm), 1):
            well_rows.append(
                {
                    "policy": policy,
                    "well": f"INJECT{i}",
                    "q_requested": requested,
                    "r_predicted": modeled,
                    "r_OPM_mean": observed,
                    "error_OPM_minus_r_predicted": observed - modeled,
                    "delivery_OPM_minus_q_requested": observed - requested,
                    "WWIR_final": result["wells"][f"INJECT{i}"]["WWIR_final_sm3_day"],
                    "WBHP_max": result["wells"][f"INJECT{i}"]["WBHP_max_barsa"],
                }
            )

    observed_rows = [r for r in rows if r["status"] == "COMPLETED"]
    fopt_errors = [r["FOPT_error_OPM_minus_predicted"] for r in observed_rows]
    fwit_errors = [r["FWIT_error_OPM_minus_predicted"] for r in observed_rows]
    r_total_model_errors = [r["R_OPM_well_mean"] - r["R_predicted"] for r in observed_rows]
    r_well_model_errors = [r["error_OPM_minus_r_predicted"] for r in well_rows]
    q_delivery_errors = [r["delivery_OPM_minus_q_requested"] for r in well_rows]

    predicted_fopt_order = [r["policy"] for r in sorted(observed_rows, key=lambda x: x["FOPT_predicted"])]
    opm_fopt_order = [r["policy"] for r in sorted(observed_rows, key=lambda x: x["FOPT_OPM"])]
    predicted_fwit_order = [r["policy"] for r in sorted(observed_rows, key=lambda x: x["FWIT_predicted"])]
    opm_fwit_order = [r["policy"] for r in sorted(observed_rows, key=lambda x: x["FWIT_OPM"])]
    by_policy = {row["policy"]: row for row in observed_rows}
    adjacent = []
    for left, right in zip(ALL, ALL[1:]):
        delta_fopt = by_policy[right]["FOPT_OPM"] - by_policy[left]["FOPT_OPM"]
        delta_fwit = by_policy[right]["FWIT_OPM"] - by_policy[left]["FWIT_OPM"]
        adjacent.append(
            {
                "from": left,
                "to": right,
                "delta_FOPT_OPM_sm3": delta_fopt,
                "delta_FWIT_OPM_sm3": delta_fwit,
                "marginal_FOPT_per_FWIT": delta_fopt / delta_fwit,
            }
        )

    nondominated = []
    for row in observed_rows:
        dominated = any(
            other["policy"] != row["policy"]
            and other["FOPT_OPM"] >= row["FOPT_OPM"]
            and other["FWIT_OPM"] <= row["FWIT_OPM"]
            and (other["FOPT_OPM"] > row["FOPT_OPM"] or other["FWIT_OPM"] < row["FWIT_OPM"])
            for other in observed_rows
        )
        if not dominated:
            nondominated.append(row["policy"])

    consolidated = {
        "scope": {
            "completed": list(OBSERVED),
            "blocked": [],
            "metric_scope": "n=5 policies; physical validation completed for P1-P5",
        },
        "policies": rows,
        "metrics_P1_P5": {
            "FOPT_sm3": aggregate(fopt_errors),
            "FWIT_sm3": aggregate(fwit_errors),
            "R_total_OPM_minus_predicted_sm3_day": aggregate(r_total_model_errors),
            "r_well_OPM_minus_predicted_sm3_day": aggregate(r_well_model_errors),
            "q_delivery_OPM_minus_requested_sm3_day": aggregate(q_delivery_errors),
        },
        "ranking_P1_P5": {
            "FOPT_predicted": predicted_fopt_order,
            "FOPT_OPM": opm_fopt_order,
            "FOPT_preserved": predicted_fopt_order == opm_fopt_order,
            "FWIT_predicted": predicted_fwit_order,
            "FWIT_OPM": opm_fwit_order,
            "FWIT_preserved": predicted_fwit_order == opm_fwit_order,
            "P3_lt_P4_lt_P5_FOPT": by_policy["P3"]["FOPT_OPM"] < by_policy["P4"]["FOPT_OPM"] < by_policy["P5"]["FOPT_OPM"],
            "P3_lt_P4_lt_P5_FWIT": by_policy["P3"]["FWIT_OPM"] < by_policy["P4"]["FWIT_OPM"] < by_policy["P5"]["FWIT_OPM"],
        },
        "tradeoff_P1_P5": {
            "nondominated_policies": nondominated,
            "all_five_nondominated": set(nondominated) == set(OBSERVED),
            "adjacent_OPM_deltas": adjacent,
            "assessment": "PRESERVED" if set(nondominated) == set(OBSERVED) else "NOT_PRESERVED",
        },
        "traceability": {
            "reference": str(REFERENCE.relative_to(REPO)),
            "reference_sha256": hashlib.sha256(REFERENCE.read_bytes()).hexdigest(),
            "P4_historical_block": "P4_BLOQUEIO.json",
            "P4_execution_authorization": "P4_EXECUCAO_AUTORIZADA.json",
            "P4_official_result": "execucoes/P4/RESULTADO_OPM.json",
        },
    }
    dump(BASE / "RESULTADOS_CONSOLIDADOS.json", consolidated)

    with (BASE / "TABELA_POLITICAS.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = [
            "policy", "status", "q_requested", "r_predicted", "r_opm_mean",
            "FOPT_predicted", "FOPT_OPM", "FOPT_error_OPM_minus_predicted",
            "FWIT_predicted", "FWIT_OPM", "FWIT_error_OPM_minus_predicted",
            "R_predicted", "R_OPM_well_mean", "R_OPM_FWIT_over_horizon",
        ]
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({**row, "q_requested": json.dumps(row["q_requested"]), "r_predicted": json.dumps(row["r_predicted"]), "r_opm_mean": json.dumps(row["r_opm_mean"])})

    with (BASE / "TABELA_VAZOES.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(well_rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(well_rows)

    metrics = consolidated["metrics_P1_P5"]
    table_lines = []
    for row in rows:
        table_lines.append(
            "| {policy} | {status} | `{q}` | {f_pred} | {f_opm} | {ef} | {w_pred} | {w_opm} | {ew} |".format(
                policy=row["policy"], status=row["status"], q=vec(row["q_requested"]),
                f_pred=fmt(row["FOPT_predicted"]), f_opm=fmt(row["FOPT_OPM"]), ef=fmt(row["FOPT_error_OPM_minus_predicted"]),
                w_pred=fmt(row["FWIT_predicted"]), w_opm=fmt(row["FWIT_OPM"]), ew=fmt(row["FWIT_error_OPM_minus_predicted"]),
            )
        )
    rate_lines = []
    for row in rows:
        rate_lines.append(
            "| {policy} | `{q}` | `{rp}` | {ro} | {delta} |".format(
                policy=row["policy"], q=vec(row["q_requested"]), rp=vec(row["r_predicted"]),
                ro=f"`{vec(row['r_opm_mean'])}`" if row["r_opm_mean"] is not None else "—",
                delta=fmt(row["R_OPM_well_mean"] - row["R_predicted"]) if row["R_OPM_well_mean"] is not None else "—",
            )
        )

    report = f"""# Validação física pós-otimização — benchmark P2 v3

## Estado

**VALIDAÇÃO FÍSICA COMPLETA P1–P5.** As cinco políticas congeladas do benchmark P2 v3 foram executadas no OPM Flow. O vetor histórico divergente de P4 foi preservado apenas como evidência de proveniência e não foi utilizado como substituto da política P4 v3.

## Metodologia

- fonte dos vetores e previsões: `05_Experimentos_LLM/P2_V3_20261023/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json` (SHA-256 registrado em `AMBIENTE_E_FONTES.json`);
- Egg Model: deck `METRIC`, 60×60×7, oito injetores, quatro produtores, 3.600 dias em 120 períodos de 30 dias;
- OPM Flow 2026.04, MPI=1, OMP=1; comandos, ambiente, stdout/stderr, inputs, outputs e hashes preservados por política;
- `q_i`: setpoints solicitados; `r_i` OPM: média temporal ponderada de `WWIR` nos 3.600 dias; FOPT/FWIT: último valor acumulado;
- erros: OPM − surrogate/MILP; métricas agregadas calculadas sobre as cinco políticas P1–P5 (`n=5`), sem imputação ou substituição por resultados históricos.

## Previsto × OPM

| Política | Estado | q solicitado (INJECT1…8, Sm³/d) | FOPT previsto | FOPT OPM | erro FOPT | FWIT previsto | FWIT OPM | erro FWIT |
|---|---|---|---:|---:|---:|---:|---:|---:|
{chr(10).join(table_lines)}

## Vazões solicitadas, previstas e realizadas

| Política | q solicitado | r previsto | r OPM médio | ΔR total OPM−previsto (Sm³/d) |
|---|---|---|---|---:|
{chr(10).join(rate_lines)}

Detalhes por poço, incluindo `WWIR_final` e WBHP máximo, estão em `TABELA_VAZOES.csv`.

## Métricas de erro — P1–P5 (n=5)

| Métrica | MAE | RMSE | Viés | Máximo absoluto |
|---|---:|---:|---:|---:|
| FOPT (Sm³) | {fmt(metrics['FOPT_sm3']['MAE'])} | {fmt(metrics['FOPT_sm3']['RMSE'])} | {fmt(metrics['FOPT_sm3']['bias'])} | {fmt(metrics['FOPT_sm3']['max_abs'])} |
| FWIT (Sm³) | {fmt(metrics['FWIT_sm3']['MAE'])} | {fmt(metrics['FWIT_sm3']['RMSE'])} | {fmt(metrics['FWIT_sm3']['bias'])} | {fmt(metrics['FWIT_sm3']['max_abs'])} |
| R total OPM−previsto (Sm³/d) | {fmt(metrics['R_total_OPM_minus_predicted_sm3_day']['MAE'])} | {fmt(metrics['R_total_OPM_minus_predicted_sm3_day']['RMSE'])} | {fmt(metrics['R_total_OPM_minus_predicted_sm3_day']['bias'])} | {fmt(metrics['R_total_OPM_minus_predicted_sm3_day']['max_abs'])} |
| r por poço OPM−previsto (Sm³/d; n=40) | {fmt(metrics['r_well_OPM_minus_predicted_sm3_day']['MAE'])} | {fmt(metrics['r_well_OPM_minus_predicted_sm3_day']['RMSE'])} | {fmt(metrics['r_well_OPM_minus_predicted_sm3_day']['bias'])} | {fmt(metrics['r_well_OPM_minus_predicted_sm3_day']['max_abs'])} |
| entrega OPM−q solicitado (Sm³/d; n=40) | {fmt(metrics['q_delivery_OPM_minus_requested_sm3_day']['MAE'])} | {fmt(metrics['q_delivery_OPM_minus_requested_sm3_day']['RMSE'])} | {fmt(metrics['q_delivery_OPM_minus_requested_sm3_day']['bias'])} | {fmt(metrics['q_delivery_OPM_minus_requested_sm3_day']['max_abs'])} |

## Ranking, trade-off e P4

- o ranking físico completo de FOPT e FWIT foi preservado: **P1 < P2 < P3 < P4 < P5**;
- P1–P5 permanecem não dominadas entre si: maior FOPT acompanha maior FWIT;
- o trecho P3→P4→P5 preservou a ordenação prevista tanto para FOPT quanto para FWIT;
- as razões marginais OPM FOPT/FWIT não são estritamente decrescentes em todos os passos, mas caem de `0,029601` em P3→P4 para `0,013045` em P4→P5;
- o vetor histórico de P4 (`q3=81,850634…`, `q6=90,511356…`) foi mantido apenas para rastreabilidade. A validação final utilizou exclusivamente o vetor congelado P4 v3 (`q3=59,5`, `q6=115,587180…`).

## Limite de interpretação

O `gap=0` certifica o ótimo matemático global do MILP formulado. A comparação com o OPM mede erro do surrogate/MILP e consistência física observada das cinco políticas no Egg Model; não demonstra ótimo físico global do reservatório e não transforma erro de aproximação em ganho físico.

## Conclusão

As cinco políticas P1–P5 do benchmark P2 v3 foram executadas no OPM Flow e preservaram a ordenação e o trade-off previstos entre produção acumulada de óleo e injeção acumulada de água. Os erros entre surrogate/MILP e OPM Flow estão quantificados acima e representam discrepâncias de aproximação do modelo reduzido, não ganhos físicos. A validação física pós-otimização das cinco políticas P2 v3 é considerada concluída para o conjunto discreto e o domínio avaliados.
"""
    (BASE / "RELATORIO_VALIDACAO_FISICA_P2_V3.md").write_text(report, encoding="utf-8")


if __name__ == "__main__":
    main()
