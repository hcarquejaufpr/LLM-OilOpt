"""Reconstrói cenários existentes sem executar solver, LLM ou OPM."""
import csv
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).with_name("cenarios_reconstruidos.csv")


def rows(path):
    with (ROOT / path).open(newline="") as handle:
        return list(csv.DictReader(handle))


def number(value):
    return float(value) if value not in (None, "") else None


def make_row(source, case_id, role, q, fopt, fwit, wbhp, near, derating,
             realized, horizon, status, mean_source="", derating_wells=""):
    total = sum(q) if all(x is not None for x in q) else None
    return dict(source=source, case_id=case_id, role=role,
                **{f"INJECT{i}_requested": q[i-1] for i in range(1, 9)},
                Qcontrol_requested=sum(q[i-1] for i in (3, 6, 7, 8)) if total is not None else None,
                Qtotal_requested=total, Qtotal_realized_mean=realized,
                Qtotal_FWIT_over_T=fwit / horizon if fwit is not None and horizon else None,
                Qrealized_mean_source=mean_source, FOPT_final=fopt, FWIT_final=fwit,
                WBHP_max_all=wbhp, near_419_9_samples_sum=near,
                derating_samples_sum=derating, derating_wells=derating_wells,
                T_final_days=horizon, status=status)


def main():
    result = []
    historical = defaultdict(list)
    for item in rows("03_Modelo_Reduzido/resumo_wbhp_cenarios.csv"):
        historical[(item["grupo"], item["cenario"])].append(item)
    std = {(x["origem"], x["scenario_id"]): x for x in rows(
        "04_Egg_Model/resultados_selecionados/modelo-reduzido-01/dataset_cenarios_otimizacao_padronizado.csv")}
    ml2 = {x["scenario_id"]: x for x in rows("06_Resultados/ml2-final-analysis/ml2_top_oil.csv")}
    ml2.update({x["scenario_id"]: x for x in rows("06_Resultados/ml2-final-analysis/ml2_top_water.csv")})
    origins = {"egg-manual-17": "manual17", "egg-night-01": "night01",
               "egg-refined-01": "refined01", "egg-final-probe": "finalprobe"}
    for (group, case_id), records in sorted(historical.items()):
        wells = {x["poco"]: x for x in records}
        if len(wells) != 8:
            raise ValueError((group, case_id, len(wells)))
        q = [number(wells[f"INJECT{i}"]["WWIR_solicitada"]) for i in range(1, 9)]
        if group == "resultados" and case_id == "egg-baseline":
            q = [79.5] * 8  # Schedule documentado em rodada_noturna/DIAGNOSTICO_CALIBRACAO.md.
        matching = std.get((origins.get(group), case_id))
        matching = matching or (ml2.get(case_id) if group == "egg-ml2-broad-search" else None)
        realized = number(matching.get("total_WWIR_avg")) if matching else None
        first = records[0]
        horizon = number(first["T_final_dias"])
        result.append(make_row(f"resumo_wbhp_cenarios.csv:{group}", case_id, "historico",
            q, number(first["FOPT_final"]), number(first["FWIT_final"]),
            max(number(x["WBHP_max_bar"]) for x in records),
            sum(int(x["amostras_WBHP_ge_419_9bar"] or 0) for x in records),
            sum(int(x["amostras_WWIR_abaixo_solicitada"] or 0) for x in records),
            realized, horizon, "completo_3600" if horizon == 3600 else "incompleto",
            "WWIR_avg por poço em fonte agregada" if realized is not None else ""))

    stage1_wells = defaultdict(list)
    for x in rows("03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA1_20261019/resultados_pocos.csv"):
        stage1_wells[x["id"]].append(x)
    for x in rows("03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA1_20261019/resultados_casos.csv"):
        q = [number(x[f"INJECT{i}_rate"]) for i in range(1, 9)]
        realized = sum(number(x[f"q{i}_real_media_temporal_aprox"]) for i in range(1, 9))
        w = stage1_wells[x["case_id"]]
        result.append(make_row("Etapa1/resultados_casos.csv", x["case_id"], "ETAPA1",
            q, number(x["FOPT_final"]), number(x["FWIT_final"]),
            number(x["WBHP_max_todos_injetores"]),
            sum(int(y["amostras_ge419_9"]) for y in w),
            sum(int(y["amostras_deficit"]) for y in w), realized,
            number(x["T_final_dias"]), x["status"], "soma medias temporais WWIR"))

    stage2_wells = defaultdict(list)
    for x in rows("03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/REQUESTED_VS_REALIZED.csv"):
        stage2_wells[x["case_id"]].append(x)
    for x in rows("03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/resultados_casos.csv"):
        q = [79.5, 79.5, number(x["q3_requested"]), 79.5, 79.5,
             number(x["q6_requested"]), number(x["q7_requested"]), number(x["q8_requested"])]
        w = stage2_wells[x["case_id"]]
        result.append(make_row("Etapa2/resultados_casos.csv", x["case_id"], x["role"],
            q, number(x["FOPT_final"]), number(x["FWIT_final"]),
            number(x["WBHP_max_all_bar"]),
            sum(round(number(y["time_ge419_9_days_approx"]) / 30) for y in w),
            sum(int(y["derating_steps"]) for y in w),
            number(x["sum_realized_mean"]), number(x["T_days"]),
            x["operational_status"], "soma medias temporais WWIR",
            x["derating_wells"]))

    with OUT.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(result[0]))
        writer.writeheader()
        writer.writerows(result)
    confirmation = []
    runs = ROOT / "05_Experimentos_LLM/CAMPANHA_CONFIRMATORIA_20261019/runs"
    for path in sorted(runs.glob("CF??-?/solution.json")):
        s = json.loads(path.read_text())
        q = s["q"]
        confirmation.append(dict(par=path.parent.name[:4], condicao=path.parent.name[-1],
            INJ3=q["INJECT3"], INJ6=q["INJECT6"], INJ7=q["INJECT7"],
            INJ8=q["INJECT8"], Qcontrol=sum(q.values()),
            Qinj_total=318 + sum(q.values()), FOPT_previsto=s["FOPT_predicted"],
            status=s["status"], gap=s["solver_gap"],
            segmentos=json.dumps(s["segment_by_well"], sort_keys=True)))
    with OUT.with_name("sessoes_confirmatorias.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(confirmation[0]))
        writer.writeheader()
        writer.writerows(confirmation)
    with OUT.with_name("fronteiras_pareto.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["universo", "case_id", "source",
            "FOPT_final", "FWIT_final", "Qtotal_requested", "q3", "q6", "q7", "q8"])
        writer.writeheader()
        for universe, selection in (("historico_completo", [x for x in result
                    if x["role"] == "historico" and x["status"] == "completo_3600"]),
                    ("controlado", [x for x in result if x["role"] != "historico"])):
            best = float("-inf")
            for x in sorted(selection, key=lambda y: (y["FWIT_final"], -y["FOPT_final"])):
                if x["FOPT_final"] <= best + 1e-8:
                    continue
                best = x["FOPT_final"]
                writer.writerow(dict(universo=universe, case_id=x["case_id"],
                    source=x["source"], FOPT_final=x["FOPT_final"],
                    FWIT_final=x["FWIT_final"], Qtotal_requested=x["Qtotal_requested"],
                    **{f"q{i}": x[f"INJECT{i}_requested"] for i in (3, 6, 7, 8)}))
    assert len(confirmation) == 16
    print(f"{len(result)} registros de fonte; 669 históricos (3 incompletos) + 48 controlados")


if __name__ == "__main__":
    main()
