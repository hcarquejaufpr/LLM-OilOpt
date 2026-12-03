from pathlib import Path
import shutil
import subprocess
import csv
import traceback
from datetime import datetime

BASE_DIR = Path.home() / "OPM/resultados/egg-baseline"
OUT_DIR = Path.home() / "OPM/resultados/egg-ml2-broad-search"
FLOW = Path.home() / "OPM/bin/flow"

BASE_FOPT = 502965.625
BASE_FWPT = 1769545.875
BASE_FWIT = 2272558.0

INJECTORS = [f"INJECT{i}" for i in range(1, 9)]

FIXED = {
    "INJECT1": 79.50,
    "INJECT2": 34.50,
    "INJECT4": 34.50,
    "INJECT5": 34.50,
}

VARIABLES = ["INJECT3", "INJECT6", "INJECT7", "INJECT8"]

Q_TOTAL = 636.0
Q_VAR = Q_TOTAL - sum(FIXED.values())
STEP = 5.0

BOUNDS = {
    "INJECT3": (79.5, 148.5),
    "INJECT6": (89.5, 138.5),
    "INJECT7": (89.5, 138.5),
    "INJECT8": (89.5, 138.5),
}

def log(msg):
    print(f"[{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)

def grid(lo, hi, step):
    vals = []
    x = lo
    while x <= hi + 1e-9:
        vals.append(round(x, 6))
        x += step
    return vals

def generate_scenarios():
    scenarios = []

    vals3 = grid(*BOUNDS["INJECT3"], STEP)
    vals6 = grid(*BOUNDS["INJECT6"], STEP)
    vals7 = grid(*BOUNDS["INJECT7"], STEP)

    for q3 in vals3:
        for q6 in vals6:
            for q7 in vals7:
                q8 = Q_VAR - q3 - q6 - q7
                lo8, hi8 = BOUNDS["INJECT8"]

                if q8 < lo8 - 1e-9 or q8 > hi8 + 1e-9:
                    continue

                if abs((q8 - lo8) / STEP - round((q8 - lo8) / STEP)) > 1e-6:
                    continue

                rates = dict(FIXED)
                rates["INJECT3"] = q3
                rates["INJECT6"] = q6
                rates["INJECT7"] = q7
                rates["INJECT8"] = round(q8, 6)
                rates = {inj: rates[inj] for inj in INJECTORS}

                sid = f"q3_{q3:.1f}_q6_{q6:.1f}_q7_{q7:.1f}_q8_{q8:.1f}"
                sid = sid.replace(".", "p")

                scenarios.append({
                    "scenario_id": sid,
                    "note": "ML2 broad search: redistribuicao entre INJECT3/6/7/8",
                    "rates": rates,
                })

    scenarios.extend([
        {
            "scenario_id": "known_ml1_shift6_8_to3",
            "note": "Melhor atual validado",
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
            "scenario_id": "known_d45_balanced",
            "note": "Melhor anterior final-probe",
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
    ])

    return scenarios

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
    for method in ["numpy_vector", "get"]:
        try:
            obj = getattr(smry, method)
            return list(obj(key))
        except Exception:
            pass

    try:
        return list(smry[key])
    except Exception:
        pass

    raise KeyError(key)

def extract_results(case_dir, rates):
    from opm.io.ecl import ESmry

    esmry_file = case_dir / "EGG_MODEL_ECL.ESMRY"
    smspec_file = case_dir / "EGG_MODEL_ECL.SMSPEC"

    if esmry_file.exists():
        smry = ESmry(str(esmry_file))
    elif smspec_file.exists():
        smry = ESmry(str(smspec_file))
    else:
        raise FileNotFoundError("Não achei ESMRY nem SMSPEC")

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
        target = rates[inj]

        wwir = get_series(smry, f"WWIR:{inj}")
        wbhp = get_series(smry, f"WBHP:{inj}")

        avg_wwir = sum(wwir) / len(wwir)
        near = sum(1 for x in wbhp if x >= 419.99)
        below = sum(1 for x in wwir if x < target - 1e-4)

        result[f"{inj}_WWIR_avg"] = avg_wwir
        result[f"{inj}_WWIR_min"] = min(wwir)
        result[f"{inj}_WWIR_max"] = max(wwir)
        result[f"{inj}_WBHP_avg"] = sum(wbhp) / len(wbhp)
        result[f"{inj}_WBHP_max"] = max(wbhp)
        result[f"{inj}_near_420bar"] = near
        result[f"{inj}_below_target"] = below

        total_wwir_avg += avg_wwir
        total_near += near
        total_below += below

    result["total_WWIR_avg"] = total_wwir_avg
    result["total_near_420bar"] = total_near
    result["total_below_target"] = total_below

    return result

def cleanup_heavy_files(case_dir):
    patterns = ["*.UNRST", "*.EGRID", "*.INIT", "*.DBG", "*.PRT"]
    for pattern in patterns:
        for f in case_dir.glob(pattern):
            try:
                f.unlink()
            except Exception:
                pass

def write_csv(path, rows):
    if not rows:
        return

    fields = []
    for r in rows:
        for k in r.keys():
            if k not in fields:
                fields.append(k)

    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)

def write_summary(path, rows):
    ok = [r for r in rows if r.get("status") == "ok"]
    ok = sorted(ok, key=lambda r: float(r["delta_FOPT"]), reverse=True)

    with path.open("w") as f:
        f.write("Ranking parcial ML2 broad search\n")
        f.write("=" * 100 + "\n")
        f.write(f"{'cenario':42s} {'Delta_FOPT':>12s} {'%FOPT':>8s} {'Delta_FWIT':>12s} {'%FWIT':>8s} {'WWIR_avg':>10s} {'near420':>8s}\n")

        for r in ok[:50]:
            pct_fopt = 100 * float(r["delta_FOPT"]) / BASE_FOPT
            pct_fwit = 100 * float(r["delta_FWIT"]) / BASE_FWIT

            f.write(
                f"{r['scenario_id']:42s} "
                f"{float(r['delta_FOPT']):12.2f} "
                f"{pct_fopt:8.3f} "
                f"{float(r['delta_FWIT']):12.2f} "
                f"{pct_fwit:8.3f} "
                f"{float(r['total_WWIR_avg']):10.2f} "
                f"{str(r['total_near_420bar']):>8s}\n"
            )

def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    scenarios = generate_scenarios()

    manifest_path = OUT_DIR / "ml2_broad_manifest.csv"
    results_path = OUT_DIR / "ml2_broad_results.csv"
    summary_path = OUT_DIR / "ml2_broad_summary.txt"

    log("Iniciando ML2 broad search")
    log(f"Saída: {OUT_DIR}")
    log(f"Cenários gerados: {len(scenarios)}")
    log(f"Malha: {STEP} Sm3/dia")

    manifest_rows = []
    for sc in scenarios:
        row = {
            "scenario_id": sc["scenario_id"],
            "note": sc["note"],
            "total_requested_rate": sum(sc["rates"].values()),
        }
        for inj in INJECTORS:
            row[f"{inj}_rate"] = sc["rates"][inj]
        manifest_rows.append(row)

    write_csv(manifest_path, manifest_rows)

    rows = []
    if results_path.exists():
        with results_path.open() as f:
            rows = list(csv.DictReader(f))

    done = {r["scenario_id"] for r in rows if r.get("status") == "ok"}

    for idx, sc in enumerate(scenarios, start=1):
        sid = sc["scenario_id"]

        if sid in done:
            log(f"[{idx}/{len(scenarios)}] Pulando {sid}: já concluído")
            continue

        case_dir = OUT_DIR / sid

        log("=" * 100)
        log(f"[{idx}/{len(scenarios)}] Rodando {sid}")
        log(sc["note"])
        log("Vazões: " + ", ".join(f"{inj}={sc['rates'][inj]:.2f}" for inj in INJECTORS))

        try:
            copy_case(case_dir)
            replace_wconinje(case_dir / "SCHEDULE_NEW.INC", sc["rates"])

            flow_log = case_dir / "flow.log"

            with flow_log.open("w") as lf:
                proc = subprocess.run(
                    [str(FLOW), "EGG_MODEL_ECL.DATA"],
                    cwd=case_dir,
                    stdout=lf,
                    stderr=subprocess.STDOUT,
                )

            row = {
                "scenario_id": sid,
                "note": sc["note"],
                "status": "ok" if proc.returncode == 0 else "flow_error",
                "return_code": proc.returncode,
                "total_requested_rate": sum(sc["rates"].values()),
            }

            for inj in INJECTORS:
                row[f"{inj}_rate"] = sc["rates"][inj]

            if proc.returncode == 0:
                extracted = extract_results(case_dir, sc["rates"])
                row.update(extracted)

                log(
                    f"Concluído {sid}: "
                    f"ΔFOPT={row['delta_FOPT']:.2f} "
                    f"ΔFWIT={row['delta_FWIT']:.2f} "
                    f"near420={row['total_near_420bar']}"
                )
            else:
                log(f"Erro no Flow em {sid}: return_code={proc.returncode}")

        except Exception as e:
            row = {
                "scenario_id": sid,
                "note": sc["note"],
                "status": "error",
                "error": repr(e),
                "traceback": traceback.format_exc(limit=3),
                "total_requested_rate": sum(sc["rates"].values()),
            }

            for inj in INJECTORS:
                row[f"{inj}_rate"] = sc["rates"][inj]

            log(f"Erro em {sid}: {repr(e)}")

        rows.append(row)

        write_csv(results_path, rows)
        write_summary(summary_path, rows)
        cleanup_heavy_files(case_dir)

    log("=" * 100)
    log("ML2 broad search finalizado")
    log(f"Resultados: {results_path}")
    log(f"Resumo: {summary_path}")

if __name__ == "__main__":
    main()
