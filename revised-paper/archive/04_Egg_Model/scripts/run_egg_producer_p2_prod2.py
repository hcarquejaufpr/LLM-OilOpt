#!/usr/bin/env python3
from __future__ import annotations

import csv
import importlib.util
import subprocess
from pathlib import Path
from datetime import datetime

HOME = Path.home()

p1b_path = HOME / "OPM/scripts/run_egg_producer_p1b.py"
spec = importlib.util.spec_from_file_location("p1b", p1b_path)
p1b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(p1b)

OUT = HOME / "OPM/resultados/egg-producer-p2-prod2"
FLOW = HOME / "OPM/bin/flow"
DECK = "EGG_MODEL_ECL.DATA"
SCHEDULE = "SCHEDULE_NEW.INC"

BEST_ML2_INJECTION = {
    "INJECT1": 79.5,
    "INJECT2": 34.5,
    "INJECT3": 99.5,
    "INJECT4": 34.5,
    "INJECT5": 34.5,
    "INJECT6": 124.5,
    "INJECT7": 104.5,
    "INJECT8": 124.5,
}

PROD2_LEVELS = [375, 380, 382.5, 385, 387.5, 390, 392.5, 395, 397.5, 400]

SCENARIOS = []
for bhp in PROD2_LEVELS:
    sid = f"p2_prod2_{str(bhp).replace('.', 'p')}"
    desc = f"PROD2 BHP={bhp}, demais produtores em 395"
    prod = {"PROD1": 395, "PROD2": bhp, "PROD3": 395, "PROD4": 395}
    SCENARIOS.append((sid, desc, prod))

def log(msg):
    print(f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {msg}", flush=True)

def append_result(path, row):
    exists = path.exists()
    with path.open("a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(row.keys()))
        if not exists:
            w.writeheader()
        w.writerow(row)

def read_done(path):
    if not path.exists():
        return set()
    with path.open() as f:
        return {r["scenario_id"] for r in csv.DictReader(f) if r.get("status") == "ok"}

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    results_csv = OUT / "producer_p2_prod2_results.csv"
    manifest_csv = OUT / "producer_p2_prod2_manifest.csv"

    with manifest_csv.open("w", newline="") as f:
        fields = ["scenario_id", "description"] + list(BEST_ML2_INJECTION.keys()) + ["PROD1_BHP", "PROD2_BHP", "PROD3_BHP", "PROD4_BHP"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for sid, desc, prod in SCENARIOS:
            row = {"scenario_id": sid, "description": desc}
            row.update(BEST_ML2_INJECTION)
            row.update({f"{k}_BHP": v for k, v in prod.items()})
            w.writerow(row)

    done = read_done(results_csv)

    for idx, (sid, desc, prod_bhp) in enumerate(SCENARIOS, 1):
        if sid in done:
            log(f"[{idx}/{len(SCENARIOS)}] Pulando {sid}, já OK")
            continue

        log("=" * 90)
        log(f"[{idx}/{len(SCENARIOS)}] Rodando {sid}")
        log(desc)

        case_dir = OUT / sid
        p1b.copy_case(case_dir)

        p1b.replace_injectors(case_dir / SCHEDULE, BEST_ML2_INJECTION)
        p1b.replace_producers(case_dir / DECK, prod_bhp)

        with (case_dir / "flow.log").open("w") as f:
            proc = subprocess.run([str(FLOW), DECK], cwd=case_dir, stdout=f, stderr=subprocess.STDOUT)

        row = {
            "scenario_id": sid,
            "description": desc,
            **BEST_ML2_INJECTION,
            **{f"{k}_BHP": v for k, v in prod_bhp.items()},
            "status": "ok" if proc.returncode == 0 else "flow_error",
        }

        if proc.returncode == 0:
            try:
                row.update(p1b.extract_summary(case_dir))
                log(f"Concluído {sid}: ΔFOPT={row['delta_FOPT']:.2f} ΔFWIT={row['delta_FWIT']:.2f} near420={row['total_near_420bar']}")
            except Exception as e:
                row["status"] = "extract_error"
                row["error"] = str(e)
                log(f"Erro extração {sid}: {e}")
        else:
            row["error"] = f"flow_returncode_{proc.returncode}"
            log(f"Erro Flow {sid}: returncode={proc.returncode}")

        append_result(results_csv, row)

    log("=" * 90)
    log("Lote P2 PROD2 finalizado")
    log(f"Resultados: {results_csv}")

if __name__ == "__main__":
    main()
