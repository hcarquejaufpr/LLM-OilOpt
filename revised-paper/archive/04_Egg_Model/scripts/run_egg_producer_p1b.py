#!/usr/bin/env python3
from __future__ import annotations

import csv
import shutil
import subprocess
from pathlib import Path
from datetime import datetime

HOME = Path.home()

FLOW = HOME / "OPM/bin/flow"
SOURCE = HOME / "OPM/models/egg-equinor/egg"
OUT = HOME / "OPM/resultados/egg-producer-p1b"

DECK = "EGG_MODEL_ECL.DATA"
SCHEDULE = "SCHEDULE_NEW.INC"

BASE_FOPT = 502965.625
BASE_FWIT = 2272558.0
BASE_FWPT = 1769545.875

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

SCENARIOS = [
    ("p00_prod_all395", "Melhor injeção ML2, produtores padrão", {"PROD1":395, "PROD2":395, "PROD3":395, "PROD4":395}),
    ("p01_prod_all385", "Todos produtores mais agressivos", {"PROD1":385, "PROD2":385, "PROD3":385, "PROD4":385}),
    ("p02_prod_all405", "Todos produtores menos agressivos", {"PROD1":405, "PROD2":405, "PROD3":405, "PROD4":405}),
    ("p03_prod2_385", "Apenas PROD2 mais agressivo", {"PROD1":395, "PROD2":385, "PROD3":395, "PROD4":395}),
    ("p04_prod2_405", "Apenas PROD2 menos agressivo", {"PROD1":395, "PROD2":405, "PROD3":395, "PROD4":395}),
    ("p05_prod1_405", "Apenas PROD1 menos agressivo", {"PROD1":405, "PROD2":395, "PROD3":395, "PROD4":395}),
    ("p06_prod3_405", "Apenas PROD3 menos agressivo", {"PROD1":395, "PROD2":395, "PROD3":405, "PROD4":395}),
    ("p07_prod4_405", "Apenas PROD4 menos agressivo", {"PROD1":395, "PROD2":395, "PROD3":395, "PROD4":405}),
    ("p08_prod134_405_prod2_395", "PROD1/3/4 menos agressivos, PROD2 padrão", {"PROD1":405, "PROD2":395, "PROD3":405, "PROD4":405}),
    ("p09_prod134_405_prod2_385", "PROD1/3/4 menos agressivos, PROD2 mais agressivo", {"PROD1":405, "PROD2":385, "PROD3":405, "PROD4":405}),
]

def log(msg: str):
    print(f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {msg}", flush=True)

def copy_case(case_dir: Path):
    if case_dir.exists():
        shutil.rmtree(case_dir)

    def ignore(_dir, names):
        out = set()
        for n in names:
            u = n.upper()
            if n == ".git":
                out.add(n)
            if u.endswith((".UNRST", ".EGRID", ".INIT", ".PRT", ".DBG")):
                out.add(n)
        return out

    shutil.copytree(SOURCE, case_dir, ignore=ignore)

def replace_block(path: Path, keyword: str, block_lines: list[str]):
    lines = path.read_text(errors="ignore").splitlines()
    new = []
    i = 0
    replaced = 0

    while i < len(lines):
        s = lines[i].strip().upper()

        if s.startswith(keyword):
            new.extend(block_lines)
            replaced += 1

            i += 1
            while i < len(lines):
                if lines[i].strip().startswith("/"):
                    i += 1
                    break
                i += 1
            continue

        new.append(lines[i])
        i += 1

    if replaced == 0:
        raise RuntimeError(f"Não encontrei bloco {keyword} em {path}")

    path.write_text("\n".join(new) + "\n")

def replace_injectors(schedule_path: Path, inj_rates: dict):
    block = ["WCONINJE"]
    for w, q in inj_rates.items():
        block.append(f" '{w}' 'WATER' 'OPEN' 'RATE' {q:.6f} 1* 420 /")
    block.append("/")
    replace_block(schedule_path, "WCONINJE", block)

def replace_producers(deck_path: Path, prod_bhp: dict):
    # Mantém a ordem original visual do deck: PROD1, PROD3, PROD2, PROD4
    order = ["PROD1", "PROD3", "PROD2", "PROD4"]
    block = ["WCONPROD"]
    for w in order:
        bhp = prod_bhp[w]
        block.append(f" '{w}' 'OPEN' 'BHP' 5* {bhp:.6f} /")
    block.append("/")
    replace_block(deck_path, "WCONPROD", block)

def extract_summary(case_dir: Path):
    from opm.io.ecl import ESmry

    smry = None
    for c in [case_dir / "EGG_MODEL_ECL.SMSPEC", case_dir / "EGG_MODEL_ECL.ESMRY"]:
        if c.exists():
            try:
                smry = ESmry(str(c))
                break
            except Exception:
                pass

    if smry is None:
        raise RuntimeError("Não consegui abrir SMSPEC/ESMRY")

    def arr(key):
        try:
            return list(smry[key])
        except Exception:
            return []

    def last(key):
        a = arr(key)
        return float(a[-1]) if a else 0.0

    fopt = last("FOPT")
    fwit = last("FWIT")
    fwpt = last("FWPT")

    near420 = 0
    for i in range(1, 9):
        a = arr(f"WBHP:INJECT{i}")
        near420 += sum(1 for x in a if float(x) >= 419.9)

    out = {
        "FOPT": fopt,
        "FWIT": fwit,
        "FWPT": fwpt,
        "delta_FOPT": fopt - BASE_FOPT,
        "delta_FWIT": fwit - BASE_FWIT,
        "delta_FWPT": fwpt - BASE_FWPT,
        "pct_FOPT": 100 * (fopt - BASE_FOPT) / BASE_FOPT,
        "pct_FWIT": 100 * (fwit - BASE_FWIT) / BASE_FWIT,
        "total_near_420bar": near420,
    }

    for p in ["PROD1", "PROD2", "PROD3", "PROD4"]:
        out[f"final_WBHP_{p}"] = last(f"WBHP:{p}")
        out[f"final_WOPR_{p}"] = last(f"WOPR:{p}")
        out[f"final_WWPR_{p}"] = last(f"WWPR:{p}")

    return out

def read_existing(results_csv: Path):
    if not results_csv.exists():
        return set()
    with results_csv.open() as f:
        return {r["scenario_id"] for r in csv.DictReader(f) if r.get("status") == "ok"}

def append_result(results_csv: Path, row: dict):
    exists = results_csv.exists()
    fieldnames = list(row.keys())
    with results_csv.open("a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        if not exists:
            w.writeheader()
        w.writerow(row)

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    results_csv = OUT / "producer_p1b_results.csv"
    manifest_csv = OUT / "producer_p1b_manifest.csv"

    with manifest_csv.open("w", newline="") as f:
        fieldnames = ["scenario_id", "description"] + list(BEST_ML2_INJECTION.keys()) + ["PROD1_BHP", "PROD2_BHP", "PROD3_BHP", "PROD4_BHP"]
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for sid, desc, prod in SCENARIOS:
            row = {"scenario_id": sid, "description": desc}
            row.update(BEST_ML2_INJECTION)
            row.update({f"{k}_BHP": v for k, v in prod.items()})
            w.writerow(row)

    done = read_existing(results_csv)

    for idx, (sid, desc, prod_bhp) in enumerate(SCENARIOS, 1):
        if sid in done:
            log(f"[{idx}/{len(SCENARIOS)}] Pulando {sid}, já OK")
            continue

        log("=" * 90)
        log(f"[{idx}/{len(SCENARIOS)}] Rodando {sid}")
        log(desc)
        log("BHP produtores: " + ", ".join(f"{k}={v}" for k, v in prod_bhp.items()))

        case_dir = OUT / sid
        copy_case(case_dir)

        replace_injectors(case_dir / SCHEDULE, BEST_ML2_INJECTION)
        replace_producers(case_dir / DECK, prod_bhp)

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
                row.update(extract_summary(case_dir))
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
    log("Lote P1b produtores finalizado")
    log(f"Resultados: {results_csv}")
    log(f"Manifest: {manifest_csv}")

if __name__ == "__main__":
    main()
