#!/usr/bin/env python3
"""Extrai séries OPM de WBHP/WWIR sem alterar os resultados de origem.

Fontes: arquivos EGG_MODEL_ECL.SMSPEC e seus .UNSMRY/.ESMRY associados no
backup OPM. Os CSVs de resultados existentes são usados somente para recuperar
as vazões solicitadas já registradas por cenário.
"""

from __future__ import annotations

import csv
import math
from collections import Counter
from pathlib import Path

from opm.io.ecl import ESmry


ROOT = Path("${OPM_ROOT}/backup_snapshot/resultados")
OUTPUT_DIR = Path("${PROJECT_ROOT}/03_Modelo_Reduzido")
SERIES_FILE = OUTPUT_DIR / "dados_wbhp_cenarios.csv"
SUMMARY_FILE = OUTPUT_DIR / "resumo_wbhp_cenarios.csv"
QUALITY_FILE = OUTPUT_DIR / "qualidade_extracao_wbhp.txt"


def number(value: str | None) -> float | None:
    if value is None or value.strip() == "":
        return None
    try:
        return float(value)
    except ValueError:
        return None


def result_csvs() -> list[Path]:
    return [
        ROOT / "egg-manual-17/scenario_results.csv",
        ROOT / "egg-ml2-broad-search/ml2_broad_results.csv",
        ROOT / "egg-ml1-validation/ml1_validation_results.csv",
        ROOT / "egg-refined-01/refined_results.csv",
        ROOT / "egg-night-01/night_results.csv",
        ROOT / "egg-final-probe/final_probe_results.csv",
    ]


def requested_rates() -> dict[tuple[str, str], dict[str, float | None]]:
    rates: dict[tuple[str, str], dict[str, float | None]] = {}
    for source in result_csvs():
        group = source.parent.name
        if not source.exists():
            continue
        with source.open(newline="", encoding="utf-8") as stream:
            for row in csv.DictReader(stream):
                scenario = row.get("scenario_id")
                if not scenario:
                    continue
                well_rates = {}
                for index in range(1, 9):
                    well = f"INJECT{index}"
                    well_rates[well] = number(
                        row.get(f"{well}_rate") or row.get(f"{well}_requested_rate")
                    )
                rates[(group, scenario)] = well_rates
    return rates


def series(summary: ESmry, key: str) -> list[float] | None:
    try:
        values = list(summary[key])
    except Exception:
        return None
    return values if values else None


def value_at(values: list[float] | None, index: int) -> float | None:
    if values is None or index >= len(values):
        return None
    value = values[index]
    return float(value) if math.isfinite(value) else None


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    rates_by_scenario = requested_rates()
    smspec_files = sorted(ROOT.rglob("EGG_MODEL_ECL.SMSPEC"))
    scenario_count = 0
    series_count = 0
    missing_wbhp = []
    horizons = Counter()
    source_rows = 0

    fields = [
        "grupo", "cenario", "tempo_dias", "poco", "WBHP_bar", "WWIR_real",
        "WWIR_solicitada", "FOPT", "FWIT", "FWPT", "arquivo_smspec",
    ]
    summary_fields = [
        "grupo", "cenario", "poco", "amostras", "T_final_dias", "WBHP_min_bar",
        "WBHP_max_bar", "WBHP_final_bar", "WWIR_real_min", "WWIR_real_max",
        "WWIR_real_final", "WWIR_solicitada", "amostras_WBHP_ge_419_9bar",
        "amostras_WWIR_abaixo_solicitada", "FOPT_final", "FWIT_final", "FWPT_final",
        "arquivo_smspec",
    ]
    with SERIES_FILE.open("w", newline="", encoding="utf-8") as output, SUMMARY_FILE.open(
        "w", newline="", encoding="utf-8"
    ) as summary_output:
        writer = csv.DictWriter(output, fieldnames=fields)
        summary_writer = csv.DictWriter(summary_output, fieldnames=summary_fields)
        writer.writeheader()
        summary_writer.writeheader()

        for smspec in smspec_files:
            scenario_dir = smspec.parent
            group = scenario_dir.parent.name
            scenario = scenario_dir.name
            try:
                smry = ESmry(str(smspec))
                time = series(smry, "TIME")
            except Exception as error:
                missing_wbhp.append(f"{group}/{scenario}: erro ao abrir ({error})")
                continue
            if time is None:
                missing_wbhp.append(f"{group}/{scenario}: TIME ausente")
                continue
            scenario_count += 1
            horizons[round(float(time[-1]), 8)] += 1
            fopt, fwit, fwpt = series(smry, "FOPT"), series(smry, "FWIT"), series(smry, "FWPT")
            requested = rates_by_scenario.get((group, scenario), {})

            for index in range(1, 9):
                well = f"INJECT{index}"
                wbhp = series(smry, f"WBHP:{well}")
                wwir = series(smry, f"WWIR:{well}")
                if wbhp is None:
                    missing_wbhp.append(f"{group}/{scenario}/{well}: WBHP ausente")
                    continue
                series_count += 1
                requested_rate = requested.get(well)
                points = min(len(time), len(wbhp))
                for row_index in range(points):
                    writer.writerow({
                        "grupo": group,
                        "cenario": scenario,
                        "tempo_dias": value_at(time, row_index),
                        "poco": well,
                        "WBHP_bar": value_at(wbhp, row_index),
                        "WWIR_real": value_at(wwir, row_index),
                        "WWIR_solicitada": requested_rate,
                        "FOPT": value_at(fopt, row_index),
                        "FWIT": value_at(fwit, row_index),
                        "FWPT": value_at(fwpt, row_index),
                        "arquivo_smspec": str(smspec),
                    })
                    source_rows += 1
                valid_wbhp = [float(item) for item in wbhp[:points] if math.isfinite(item)]
                valid_wwir = [float(item) for item in (wwir or [])[:points] if math.isfinite(item)]
                summary_writer.writerow({
                    "grupo": group,
                    "cenario": scenario,
                    "poco": well,
                    "amostras": points,
                    "T_final_dias": value_at(time, points - 1),
                    "WBHP_min_bar": min(valid_wbhp) if valid_wbhp else None,
                    "WBHP_max_bar": max(valid_wbhp) if valid_wbhp else None,
                    "WBHP_final_bar": value_at(wbhp, points - 1),
                    "WWIR_real_min": min(valid_wwir) if valid_wwir else None,
                    "WWIR_real_max": max(valid_wwir) if valid_wwir else None,
                    "WWIR_real_final": value_at(wwir, points - 1),
                    "WWIR_solicitada": requested_rate,
                    "amostras_WBHP_ge_419_9bar": sum(item >= 419.9 for item in valid_wbhp),
                    "amostras_WWIR_abaixo_solicitada": (
                        sum(item < requested_rate - 1e-6 for item in valid_wwir)
                        if requested_rate is not None else None
                    ),
                    "FOPT_final": value_at(fopt, points - 1),
                    "FWIT_final": value_at(fwit, points - 1),
                    "FWPT_final": value_at(fwpt, points - 1),
                    "arquivo_smspec": str(smspec),
                })

    with QUALITY_FILE.open("w", encoding="utf-8") as output:
        output.write(f"Sumários encontrados: {len(smspec_files)}\n")
        output.write(f"Cenários com TIME lido: {scenario_count}\n")
        output.write(f"Séries WBHP extraídas: {series_count}\n")
        output.write(f"Linhas de série exportadas: {source_rows}\n")
        output.write("Horizontes finais TIME (dias):\n")
        for horizon, count in sorted(horizons.items()):
            output.write(f"  {horizon}: {count} cenários\n")
        output.write(f"Ocorrências sem cobertura WBHP/TIME: {len(missing_wbhp)}\n")
        for issue in missing_wbhp:
            output.write(f"  {issue}\n")


if __name__ == "__main__":
    main()
