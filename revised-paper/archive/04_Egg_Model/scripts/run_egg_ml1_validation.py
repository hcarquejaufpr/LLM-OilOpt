from pathlib import Path
import shutil
import subprocess
import csv
import os
import traceback
from datetime import datetime

BASE_DIR = Path.home() / "OPM/resultados/egg-baseline"
OUT_DIR = Path.home() / "OPM/resultados/egg-ml1-validation"
FLOW = Path.home() / "OPM/bin/flow"

BASE_FOPT = 502965.625
BASE_FWPT = 1769545.875
BASE_FWIT = 2272558.0

INJECTORS = [f"INJECT{i}" for i in range(1, 9)]

SCENARIOS = [
    {
        "scenario_id": "ml1_linear_best",
        "note": "Solução direta do modelo linear simples",
        "rates": {
            "INJECT1": 79.50,
            "INJECT2": 34.50,
            "INJECT3": 79.50,
            "INJECT4": 34.50,
            "INJECT5": 34.50,
            "INJECT6": 128.10,
            "INJECT7": 117.30,
            "INJECT8": 128.10,
        },
    },
    {
        "scenario_id": "ml1_shift8_to3_10",
        "note": "Tira 10 de INJECT8 e coloca em INJECT3",
        "rates": {
            "INJECT1": 79.50,
            "INJECT2": 34.50,
            "INJECT3": 89.50,
            "INJECT4": 34.50,
            "INJECT5": 34.50,
            "INJECT6": 128.10,
            "INJECT7": 117.30,
            "INJECT8": 118.10,
        },
    },
    {
        "scenario_id": "ml1_shift6_to3_10",
        "note": "Tira 10 de INJECT6 e coloca em INJECT3",
        "rates": {
            "INJECT1": 79.50,
            "INJECT2": 34.50,
            "INJECT3": 89.50,
            "INJECT4": 34.50,
            "INJECT5": 34.50,
            "INJECT6": 118.10,
            "INJECT7": 117.30,
            "INJECT8": 128.10,
        },
    },
    {
        "scenario_id": "ml1_shift6_8_to3",
        "note": "Tira 10 de INJECT6 e 10 de INJECT8; coloca 20 em INJECT3",
        "rates": {
            "INJECT1": 79.50,
            "INJECT2": 34.50,
            "INJECT3": 99.50,
            "INJECT4": 34.50,
            "INJECT5": 34.50,
            "INJECT6": 118.10,
            "INJECT7": 117.30,
            "INJECT8": 118.10,
        },
    },
    {
        "scenario_id": "ml1_bhp_softer",
        "note": "Versão menos agressiva em INJECT6/7/8, com mais água em INJECT3",
        "rates": {
            "INJECT1": 79.50,
            "INJECT2": 34.50,
            "INJECT3": 118.10,
            "INJECT4": 34.50,
            "INJECT5": 34.50,
            "INJECT6": 108.10,
            "INJECT7": 108.10,
            "INJECT8": 118.70,
        },
    },
    {
        "scenario_id": "best_previous_d45_balanced",
        "note": "Melhor cenário já conhecido para comparação",
        "rates": {
            "INJECT1": 79.50,
            "INJECT2": 34.50,
            "INJECT3": 128.10,
            "INJECT4": 34.50,
            "INJECT5": 34.50,
            "INJECT6": 106.50,
            "INJECT7": 117.30,
            "INJECT8": 101.10,
        },
    },
]

def log(msg):
    print(f"[{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)

def copy_case(dst):
    dst.mkdir(parents=True, exist_ok=True)

    for pattern in ["*.DATA", "*.INC"]:
        for src in BASE_DIR.glob(pattern):
            shutil.copy2(src, dst / src.name)

def replace_wconinje(schedule_path, rates):
    txt = schedule_path.read_text()
    lines = txt.splitlines()

    start = None
    end = None

    for i, line in enumerate(lines):
        if line.strip().upper() == "WCONINJE":
            start = i
            break

    if start is None:
        raise RuntimeError(f"WCONINJE não encontrado em {schedule_path}")

    for j in range(start + 1, len(lines)):
        if lines[j].strip() == "/":
            end = j
            break

    if end is None:
        raise RuntimeError(f"Fim do bloco WCONINJE não encontrado em {schedule_path}")

    new_block = ["WCONINJE"]
    for inj in INJECTORS:
        q = rates[inj]
        new_block.append(f"'{inj}'\t'WATER'\t'OPEN'\t'RATE'\t{q:.6f} 1* 420/")
    new_block.append("/")

    new_lines = lines[:start] + new_block + lines[end + 1:]
    schedule_path.write_text("\n".join(new_lines) + "\n")

def get_series(smry, key):
    try:
        return list(smry[key])
    except Exception:
        pass

    try:
        return list(smry.get(key))
    except Exception:
        pass

    try:
        return list(smry.numpy_vector(key))
    except Exception:
        pass

    raise KeyError(key)

def extract_results(case_dir):
    try:
        from opm.io.ecl import ESmry

        case_name = str(case_dir / "EGG_MODEL_ECL")
        smry = ESmry(case_name)

        FOPT = get_series(smry, "FOPT")[-1]
        FWPT = get_series(smry, "FWPT")[-1]
        FWIT = get_series(smry, "FWIT")[-1]

        result = {
            "FOPT_final": FOPT,
            "FWPT_final": FWPT,
            "FWIT_final": FWIT,
            "delta_FOPT": FOPT - BASE_FOPT,
            "delta_FWPT": FWPT - BASE_FWPT,
            "delta_FWIT": FWIT - BASE_FWIT,
        }

        total_wwir_avg = 0.0
        total_near = 0
        total_below = 0

        for inj in INJECTORS:
            wwir_key = f"WWIR:{inj}"
            wbhp_key = f"WBHP:{inj}"

            wwir = get_series(smry, wwir_key)
            wbhp = get_series(smry, wbhp_key)

            target = result.get(f"{inj}_rate_target", None)

            avg_wwir = sum(wwir) / len(wwir)
            near = sum(1 for x in wbhp if x >= 419.99)

            result[f"{inj}_WWIR_avg"] = avg_wwir
            result[f"{inj}_WBHP_max"] = max(wbhp)
            result[f"{inj}_near_420bar"] = near

            total_wwir_avg += avg_wwir
            total_near += near

        result["total_WWIR_avg"] = total_wwir_avg
        result["total_near_420bar"] = total_near

        return result

    except Exception as e:
        return {
            "extract_error": repr(e),
            "extract_traceback": traceback.format_exc(limit=2),
        }

def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    results_path = OUT_DIR / "ml1_validation_results.csv"
    manifest_path = OUT_DIR / "ml1_validation_manifest.csv"

    log("Iniciando lote ML1 validation")
    log(f"Saída: {OUT_DIR}")
    log(f"Total de cenários: {len(SCENARIOS)}")

    manifest_fields = ["scenario_id", "note"] + [f"{inj}_rate" for inj in INJECTORS] + ["total_requested_rate"]

    with manifest_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=manifest_fields)
        writer.writeheader()

        for sc in SCENARIOS:
            row = {
                "scenario_id": sc["scenario_id"],
                "note": sc["note"],
            }
            for inj in INJECTORS:
                row[f"{inj}_rate"] = sc["rates"][inj]
            row["total_requested_rate"] = sum(sc["rates"].values())
            writer.writerow(row)

    result_rows = []

    for idx, sc in enumerate(SCENARIOS, start=1):
        sid = sc["scenario_id"]
        case_dir = OUT_DIR / sid

        log("=" * 80)
        log(f"[{idx}/{len(SCENARIOS)}] Preparando {sid}")
        log(sc["note"])

        copy_case(case_dir)
        replace_wconinje(case_dir / "SCHEDULE_NEW.INC", sc["rates"])

        total_q = sum(sc["rates"].values())
        log(f"Soma das vazões solicitadas: {total_q:.2f} Sm3/dia")

        flow_log = case_dir / "flow.log"

        cmd = [str(FLOW), "EGG_MODEL_ECL.DATA"]

        log(f"Rodando OPM Flow em {case_dir}")

        with flow_log.open("w") as lf:
            proc = subprocess.run(
                cmd,
                cwd=case_dir,
                stdout=lf,
                stderr=subprocess.STDOUT,
            )

        log(f"OPM Flow terminou com código {proc.returncode}")

        row = {
            "scenario_id": sid,
            "note": sc["note"],
            "status": "ok" if proc.returncode == 0 else "flow_error",
            "return_code": proc.returncode,
            "total_requested_rate": total_q,
        }

        for inj in INJECTORS:
            row[f"{inj}_rate"] = sc["rates"][inj]

        if proc.returncode == 0:
            extracted = extract_results(case_dir)
            row.update(extracted)

        result_rows.append(row)

        all_fields = []
        for r in result_rows:
            for k in r.keys():
                if k not in all_fields:
                    all_fields.append(k)

        with results_path.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=all_fields)
            writer.writeheader()
            writer.writerows(result_rows)

        if "delta_FOPT" in row:
            log(
                f"Resultado {sid}: "
                f"ΔFOPT={row.get('delta_FOPT'):.2f}, "
                f"ΔFWIT={row.get('delta_FWIT'):.2f}, "
                f"limite={row.get('total_near_420bar')}"
            )
        else:
            log(f"Resultado {sid}: extração ainda não disponível ou falhou")

    ok_rows = [r for r in result_rows if r.get("delta_FOPT") is not None]
    ok_rows.sort(key=lambda r: float(r["delta_FOPT"]), reverse=True)

    summary_path = OUT_DIR / "ml1_validation_summary.txt"

    with summary_path.open("w") as f:
        f.write("Ranking ML1 validation\n")
        f.write("=" * 80 + "\n")
        for r in ok_rows:
            f.write(
                f"{r['scenario_id']:32s} "
                f"Delta_FOPT={float(r['delta_FOPT']):10.2f} "
                f"Delta_FWIT={float(r['delta_FWIT']):10.2f} "
                f"WWIR_avg={float(r.get('total_WWIR_avg', 0.0)):10.2f} "
                f"near420={r.get('total_near_420bar')}\n"
            )

    log("=" * 80)
    log("Lote finalizado")
    log(f"Resultados: {results_path}")
    log(f"Resumo: {summary_path}")

if __name__ == "__main__":
    main()
