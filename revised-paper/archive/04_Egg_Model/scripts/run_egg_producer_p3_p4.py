#!/usr/bin/env python3

import csv
import importlib.util
import subprocess
import sys
from datetime import datetime
from pathlib import Path

HOME = Path.home()

BASE = HOME / "OPM"
OUT = BASE / "resultados/egg-producer-p3-p4"
FLOW = BASE / "bin/flow"

BASE_FOPT = 502965.625
BASE_FWIT = 2272558.0

# Reutilizar funções já testadas no P1b
p1b_file = BASE / "scripts/run_egg_producer_p1b.py"

spec = importlib.util.spec_from_file_location("p1b", p1b_file)
p1b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(p1b)

# Estratégias de injeção
INJECTION_STRATEGIES = {
    "best_oil": [79.5, 34.5, 99.5, 34.5, 34.5, 124.5, 104.5, 124.5],

    "best_water": [79.5, 34.5, 79.5, 34.5, 34.5, 104.5, 134.5, 134.5],

    "compromise": [79.5, 34.5, 89.5, 34.5, 34.5, 134.5, 94.5, 134.5],
}

P3_BHP = [380, 385, 390, 395]
P4_BHP = [376, 378, 379, 380, 381, 382, 384]

SCENARIOS = []

# P3: cruzamento de estratégias de injeção e PROD2
for strategy in INJECTION_STRATEGIES:
    for bhp in P3_BHP:
        SCENARIOS.append((
            "P3",
            f"p3_{strategy}_prod2_{bhp}",
            strategy,
            float(bhp)
        ))

# P4: refinamento ao redor de 380 bar
for bhp in P4_BHP:
    SCENARIOS.append((
        "P4",
        f"p4_best_oil_prod2_{bhp}",
        "best_oil",
        float(bhp)
    ))

FIELDS = [
    "scenario_id", "batch", "strategy", "PROD2_BHP",
    "status", "error",
    "FOPT", "FWIT", "FWPT",
    "delta_FOPT", "pct_FOPT",
    "delta_FWIT", "pct_FWIT",
    "delta_FWPT", "total_near_420bar",
]

def log(message):
    print(
        f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {message}",
        flush=True
    )

def get_rates(strategy):
    values = INJECTION_STRATEGIES[strategy]

    return {
        f"INJECT{i+1}": float(values[i])
        for i in range(8)
    }

def get_producers(bhp):
    return {
        "PROD1": 395.0,
        "PROD2": float(bhp),
        "PROD3": 395.0,
        "PROD4": 395.0,
    }

def read_ok(path):
    if not path.exists():
        return set()

    with path.open(newline="") as f:
        return {
            row["scenario_id"]
            for row in csv.DictReader(f)
            if row.get("status") == "ok"
        }

def save_results(path, rows):
    temp = path.with_suffix(".csv.tmp")

    with temp.open("w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=FIELDS, extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)

    temp.replace(path)

def read_results(path):
    if not path.exists():
        return []

    with path.open(newline="") as f:
        return list(csv.DictReader(f))

def main():
    OUT.mkdir(parents=True, exist_ok=True)

    results_path = OUT / "producer_p3_p4_results.csv"
    manifest_path = OUT / "producer_p3_p4_manifest.csv"

    # Manifesto com todas as decisões
    manifest_rows = []

    for batch, sid, strategy, bhp in SCENARIOS:
        row = {
            "batch": batch,
            "scenario_id": sid,
            "strategy": strategy,
            "PROD2_BHP": bhp,
        }
        row.update(get_rates(strategy))
        row.update({
            f"{k}_BHP": v
            for k, v in get_producers(bhp).items()
        })
        manifest_rows.append(row)

    with manifest_path.open("w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(manifest_rows[0].keys())
        )
        writer.writeheader()
        writer.writerows(manifest_rows)

    results = read_results(results_path)
    done = read_ok(results_path)

    log(f"Total planejado: {len(SCENARIOS)}")
    log(f"Já concluídos: {len(done)}")

    # Segurança: confirmar que o HD está montado
    if not Path("${OPM_BUFFER}").is_mount():
        raise RuntimeError(
            "${OPM_BUFFER} não está montado. "
            "Execução interrompida para proteger o SSD."
        )

    for index, (batch, sid, strategy, bhp) in enumerate(
        SCENARIOS, start=1
    ):
        if sid in done:
            log(f"[{index}/19] Já concluído: {sid}")
            continue

        log("=" * 80)
        log(f"[{index}/19] {sid}")

        case_dir = OUT / sid
        injections = get_rates(strategy)
        producers = get_producers(bhp)

        row = {
            "scenario_id": sid,
            "batch": batch,
            "strategy": strategy,
            "PROD2_BHP": bhp,
            "status": "error",
            "error": "",
        }

        try:
            p1b.copy_case(case_dir)

            # Controles dos injetores
            p1b.replace_injectors(
                case_dir / "SCHEDULE_NEW.INC",
                injections
            )

            # Controles dos produtores no deck principal
            p1b.replace_producers(
                case_dir / "EGG_MODEL_ECL.DATA",
                producers
            )

            # Execução física
            with (case_dir / "flow.log").open("w") as f:
                proc = subprocess.run(
                    [str(FLOW), "EGG_MODEL_ECL.DATA"],
                    cwd=case_dir,
                    stdout=f,
                    stderr=subprocess.STDOUT
                )

            if proc.returncode != 0:
                raise RuntimeError(
                    f"OPM Flow retornou {proc.returncode}"
                )

            metrics = p1b.extract_summary(case_dir)

            row.update(metrics)
            row["status"] = "ok"

            log(
                f"Concluído: "
                f"ΔFOPT={metrics['delta_FOPT']:.2f} "
                f"ΔFWIT={metrics['delta_FWIT']:.2f} "
                f"near420={metrics['total_near_420bar']}"
            )

        except Exception as exc:
            row["error"] = str(exc)
            log(f"ERRO: {sid}: {exc}")

        # Substituir registro anterior desse cenário
        results = [
            r for r in results
            if r.get("scenario_id") != sid
        ]
        results.append(row)

        save_results(results_path, results)

    log("=" * 80)
    log("P3/P4 FINALIZADO")

    ok = sum(r.get("status") == "ok" for r in results)
    log(f"Cenários OK: {ok}/{len(SCENARIOS)}")
    log(f"Resultados: {results_path}")

if __name__ == "__main__":
    main()
