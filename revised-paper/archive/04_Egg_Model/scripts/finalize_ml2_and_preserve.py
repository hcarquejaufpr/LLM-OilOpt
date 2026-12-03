#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
from pathlib import Path
from datetime import datetime
from collections import Counter

HOME = Path.home()

BASE_FOPT = 502965.625
BASE_FWIT = 2272558.0

RESULTS_DIR = HOME / "OPM/resultados/egg-ml2-broad-search"
RESULTS_CSV = RESULTS_DIR / "ml2_broad_results.csv"
MANIFEST_CSV = RESULTS_DIR / "ml2_broad_manifest.csv"

ANALYSIS_DIR = HOME / "OPM/resultados/ml2-final-analysis"
PRESERVE_ROOT = Path("${OPM_BUFFER}/OPM/preservados/egg-ml2-preserved-full")

FLOW_BIN = HOME / "OPM/bin/flow"

MODEL_CANDIDATES = [
    HOME / "OPM/models/egg-equinor/egg",
    HOME / "OPM/models/egg",
    HOME / "OPM/resultados/egg-baseline",
]

DECK_NAME = "EGG_MODEL_ECL.DATA"
SCHEDULE_NAME = "SCHEDULE_NEW.INC"

BEST_OIL_ID = "q3_99p5_q6_124p5_q7_104p5_q8_124p5"
BEST_WATER_ID = "q3_79p5_q6_104p5_q7_134p5_q8_134p5"
COMPROMISE_ID = "q3_89p5_q6_134p5_q7_94p5_q8_134p5"
KNOWN_ML1_ID = "known_ml1_shift6_8_to3"
KNOWN_D45_ID = "known_d45_balanced"

BASELINE_RATES = {
    "INJECT1": 79.5,
    "INJECT2": 79.5,
    "INJECT3": 79.5,
    "INJECT4": 79.5,
    "INJECT5": 79.5,
    "INJECT6": 79.5,
    "INJECT7": 79.5,
    "INJECT8": 79.5,
}


def fval(row: dict, key: str, default: float = 0.0) -> float:
    try:
        value = row.get(key, "")
        if value in ("", None):
            return default
        return float(value)
    except Exception:
        return default


def read_csv(path: Path) -> list[dict]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    if fieldnames is None:
        fieldnames = list(rows[0].keys())
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def find_model_source() -> Path:
    for candidate in MODEL_CANDIDATES:
        if (candidate / DECK_NAME).exists():
            return candidate
    raise FileNotFoundError(
        "Não encontrei o deck base EGG_MODEL_ECL.DATA em nenhum caminho esperado:\n"
        + "\n".join(str(p) for p in MODEL_CANDIDATES)
    )


def scenario_rates_from_id(scenario_id: str) -> dict[str, float]:
    known = {
        KNOWN_ML1_ID: {
            "INJECT1": 79.5,
            "INJECT2": 34.5,
            "INJECT3": 99.5,
            "INJECT4": 34.5,
            "INJECT5": 34.5,
            "INJECT6": 118.1,
            "INJECT7": 117.3,
            "INJECT8": 118.1,
        },
        KNOWN_D45_ID: {
            "INJECT1": 79.5,
            "INJECT2": 34.5,
            "INJECT3": 128.1,
            "INJECT4": 34.5,
            "INJECT5": 34.5,
            "INJECT6": 106.5,
            "INJECT7": 117.3,
            "INJECT8": 101.1,
        },
    }

    if scenario_id in known:
        return known[scenario_id]

    rates = {
        "INJECT1": 79.5,
        "INJECT2": 34.5,
        "INJECT4": 34.5,
        "INJECT5": 34.5,
    }

    parts = scenario_id.split("_")
    for p in parts:
        if p.startswith("q3_"):
            pass

    # Esperado: q3_99p5_q6_124p5_q7_104p5_q8_124p5
    tokens = scenario_id.split("_")
    mapping = {
        "q3": "INJECT3",
        "q6": "INJECT6",
        "q7": "INJECT7",
        "q8": "INJECT8",
    }

    i = 0
    while i < len(tokens) - 1:
        key = tokens[i]
        if key in mapping:
            value_token = tokens[i + 1]
            value = float(value_token.replace("p", "."))
            rates[mapping[key]] = value
            i += 2
        else:
            i += 1

    missing = [w for w in [f"INJECT{i}" for i in range(1, 9)] if w not in rates]
    if missing:
        raise ValueError(f"Não consegui extrair todas as vazões de {scenario_id}. Faltando: {missing}")

    return rates


def replace_wconinje_blocks(schedule_path: Path, rates: dict[str, float]) -> None:
    original = schedule_path.read_text(errors="ignore").splitlines()
    new_lines: list[str] = []

    i = 0
    replaced = 0

    while i < len(original):
        line = original[i]
        stripped = line.strip().upper()

        if stripped.startswith("WCONINJE"):
            new_lines.append("WCONINJE")
            for inj in range(1, 9):
                well = f"INJECT{inj}"
                rate = rates[well]
                new_lines.append(f" '{well}' 'WATER' 'OPEN' 'RATE' {rate:.6f} 1* 420 /")
            new_lines.append("/")
            replaced += 1

            i += 1
            while i < len(original):
                if original[i].strip().startswith("/"):
                    i += 1
                    break
                i += 1
            continue

        new_lines.append(line)
        i += 1

    if replaced == 0:
        raise RuntimeError(f"Nenhum bloco WCONINJE encontrado em {schedule_path}")

    schedule_path.write_text("\n".join(new_lines) + "\n")


def copy_model_to_case(source: Path, case_dir: Path) -> None:
    if case_dir.exists():
        shutil.rmtree(case_dir)

    def ignore_patterns(dirpath: str, names: list[str]) -> set[str]:
        ignored = set()
        for name in names:
            upper = name.upper()
            if name == ".git":
                ignored.add(name)
            if upper.endswith((".UNRST", ".EGRID", ".INIT", ".PRT", ".DBG")):
                ignored.add(name)
        return ignored

    shutil.copytree(source, case_dir, ignore=ignore_patterns)


def run_flow_case(case_dir: Path) -> bool:
    log_path = case_dir / "flow.log"
    cmd = [str(FLOW_BIN), DECK_NAME]

    with log_path.open("w") as log:
        proc = subprocess.run(
            cmd,
            cwd=case_dir,
            stdout=log,
            stderr=subprocess.STDOUT,
            text=True,
        )

    return proc.returncode == 0


def enrich(row: dict) -> dict:
    out = dict(row)
    out["pct_FOPT"] = 100.0 * fval(row, "delta_FOPT") / BASE_FOPT
    out["pct_FWIT"] = 100.0 * fval(row, "delta_FWIT") / BASE_FWIT
    return out


def pareto_frontier(ok_rows: list[dict]) -> list[dict]:
    # Dois objetivos:
    # maximizar delta_FOPT
    # minimizar delta_FWIT, isto é, tornar mais negativo.
    rows = [enrich(r) for r in ok_rows]
    frontier = []

    for r in rows:
        r_oil = fval(r, "delta_FOPT")
        r_water = fval(r, "delta_FWIT")

        dominated = False
        for s in rows:
            if s is r:
                continue
            s_oil = fval(s, "delta_FOPT")
            s_water = fval(s, "delta_FWIT")

            better_or_equal_oil = s_oil >= r_oil
            better_or_equal_water = s_water <= r_water
            strictly_better = s_oil > r_oil or s_water < r_water

            if better_or_equal_oil and better_or_equal_water and strictly_better:
                dominated = True
                break

        if not dominated:
            frontier.append(r)

    frontier.sort(key=lambda x: (fval(x, "delta_FOPT"), -fval(x, "delta_FWIT")), reverse=True)
    return frontier


def generate_report() -> tuple[list[dict], list[dict], dict[str, dict]]:
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)

    rows = read_csv(RESULTS_CSV)
    manifest = read_csv(MANIFEST_CSV) if MANIFEST_CSV.exists() else []

    ok = [r for r in rows if r.get("status") == "ok"]
    not_ok = [r for r in rows if r.get("status") != "ok"]

    top_oil = [enrich(r) for r in sorted(ok, key=lambda r: fval(r, "delta_FOPT"), reverse=True)]
    top_water = [enrich(r) for r in sorted(ok, key=lambda r: fval(r, "delta_FWIT"))]
    pareto = pareto_frontier(ok)

    write_csv(ANALYSIS_DIR / "ml2_top_oil.csv", top_oil[:50])
    write_csv(ANALYSIS_DIR / "ml2_top_water.csv", top_water[:50])
    write_csv(ANALYSIS_DIR / "ml2_pareto_oil_water.csv", pareto)

    selected_ids = [
        ("baseline", "baseline", "Caso base"),
        ("known_ml1_shift6_8_to3", KNOWN_ML1_ID, "Referência ML1 validada"),
        ("known_d45_balanced", KNOWN_D45_ID, "Melhor cenário anterior final-probe"),
        ("best_oil", BEST_OIL_ID, "Melhor cenário por óleo no ML2"),
        ("best_water", BEST_WATER_ID, "Melhor cenário por redução de FWIT no ML2"),
        ("compromise", COMPROMISE_ID, "Cenário de compromisso óleo/água/pressão"),
    ]

    ok_by_id = {}
    for r in ok:
        ok_by_id[r["scenario_id"]] = r

    selected_rows = []
    for tag, sid, reason in selected_ids:
        if sid == "baseline":
            selected_rows.append({
                "tag": tag,
                "scenario_id": sid,
                "reason": reason,
                "delta_FOPT": 0.0,
                "pct_FOPT": 0.0,
                "delta_FWIT": 0.0,
                "pct_FWIT": 0.0,
                "total_near_420bar": "",
            })
        elif sid in ok_by_id:
            r = enrich(ok_by_id[sid])
            selected_rows.append({
                "tag": tag,
                "scenario_id": sid,
                "reason": reason,
                "delta_FOPT": fval(r, "delta_FOPT"),
                "pct_FOPT": r["pct_FOPT"],
                "delta_FWIT": fval(r, "delta_FWIT"),
                "pct_FWIT": r["pct_FWIT"],
                "total_near_420bar": fval(r, "total_near_420bar"),
            })
        else:
            selected_rows.append({
                "tag": tag,
                "scenario_id": sid,
                "reason": reason + " [NÃO ENCONTRADO COMO OK]",
                "delta_FOPT": "",
                "pct_FOPT": "",
                "delta_FWIT": "",
                "pct_FWIT": "",
                "total_near_420bar": "",
            })

    write_csv(ANALYSIS_DIR / "ml2_selected_to_preserve.csv", selected_rows)

    duplicated = [(sid, c) for sid, c in Counter(r.get("scenario_id", "") for r in rows).items() if c > 1]

    report = []
    report.append("RELATÓRIO FINAL ML2 BROAD SEARCH")
    report.append("=" * 80)
    report.append(f"Gerado em: {datetime.now()}")
    report.append(f"Resultados: {RESULTS_CSV}")
    report.append("")
    report.append(f"Cenários planejados: {len(manifest)}")
    report.append(f"Linhas no results: {len(rows)}")
    report.append(f"Cenários OK: {len(ok)}")
    report.append(f"Cenários não OK: {len(not_ok)}")
    report.append("")
    report.append("TOP 10 POR GANHO DE ÓLEO")
    report.append("-" * 80)
    report.append(f"{'rank':>4s} {'cenario':42s} {'dFOPT':>10s} {'%FOPT':>8s} {'dFWIT':>12s} {'%FWIT':>8s} {'near420':>8s}")
    for i, r in enumerate(top_oil[:10], 1):
        report.append(
            f"{i:4d} {r['scenario_id'][:42]:42s} "
            f"{fval(r, 'delta_FOPT'):10.2f} "
            f"{r['pct_FOPT']:8.3f} "
            f"{fval(r, 'delta_FWIT'):12.2f} "
            f"{r['pct_FWIT']:8.3f} "
            f"{fval(r, 'total_near_420bar'):8.0f}"
        )

    report.append("")
    report.append("TOP 10 POR REDUÇÃO DE FWIT")
    report.append("-" * 80)
    report.append(f"{'rank':>4s} {'cenario':42s} {'dFOPT':>10s} {'%FOPT':>8s} {'dFWIT':>12s} {'%FWIT':>8s} {'near420':>8s}")
    for i, r in enumerate(top_water[:10], 1):
        report.append(
            f"{i:4d} {r['scenario_id'][:42]:42s} "
            f"{fval(r, 'delta_FOPT'):10.2f} "
            f"{r['pct_FOPT']:8.3f} "
            f"{fval(r, 'delta_FWIT'):12.2f} "
            f"{r['pct_FWIT']:8.3f} "
            f"{fval(r, 'total_near_420bar'):8.0f}"
        )

    report.append("")
    report.append("CENÁRIOS SELECIONADOS PARA PRESERVAÇÃO COMPLETA")
    report.append("-" * 80)
    for r in selected_rows:
        report.append(
            f"{r['tag']:12s} | {r['scenario_id']:42s} | {r['reason']}"
        )

    report.append("")
    report.append("CENÁRIOS NÃO OK")
    report.append("-" * 80)
    if not_ok:
        for r in not_ok:
            report.append(f"{r.get('scenario_id')} | {r.get('status')}")
    else:
        report.append("Nenhum.")

    report.append("")
    report.append("DUPLICADOS")
    report.append("-" * 80)
    if duplicated:
        for sid, c in duplicated:
            report.append(f"{sid} | {c}")
    else:
        report.append("Nenhum.")

    report.append("")
    report.append("ARQUIVOS GERADOS")
    report.append("-" * 80)
    report.append(str(ANALYSIS_DIR / "ml2_top_oil.csv"))
    report.append(str(ANALYSIS_DIR / "ml2_top_water.csv"))
    report.append(str(ANALYSIS_DIR / "ml2_pareto_oil_water.csv"))
    report.append(str(ANALYSIS_DIR / "ml2_selected_to_preserve.csv"))

    (ANALYSIS_DIR / "ml2_final_report.txt").write_text("\n".join(report) + "\n", encoding="utf-8")

    return selected_rows, not_ok, ok_by_id


def preserve_selected(selected_rows: list[dict], dry_run: bool = False) -> None:
    source = find_model_source()
    PRESERVE_ROOT.mkdir(parents=True, exist_ok=True)

    log_file = ANALYSIS_DIR / "preserve_full_outputs.log"
    with log_file.open("a", encoding="utf-8") as log:
        log.write(f"\n[{datetime.now()}] Iniciando preservação completa\n")
        log.write(f"Fonte do modelo: {source}\n")
        log.write(f"Destino: {PRESERVE_ROOT}\n")

    for item in selected_rows:
        tag = item["tag"]
        sid = item["scenario_id"]

        safe_name = f"{tag}__{sid}" if sid != "baseline" else "baseline"
        case_dir = PRESERVE_ROOT / safe_name

        rates = BASELINE_RATES if sid == "baseline" else scenario_rates_from_id(sid)

        print("=" * 100)
        print(f"Preservando: {tag} | {sid}")
        print(f"Destino: {case_dir}")
        print("Vazões:", ", ".join(f"{k}={v:.2f}" for k, v in rates.items()))

        if dry_run:
            print("[DRY-RUN] Não vou copiar nem rodar.")
            continue

        copy_model_to_case(source, case_dir)

        schedule = case_dir / SCHEDULE_NAME
        if not schedule.exists():
            raise FileNotFoundError(f"Não encontrei {SCHEDULE_NAME} em {case_dir}")

        replace_wconinje_blocks(schedule, rates)

        ok = run_flow_case(case_dir)

        with (ANALYSIS_DIR / "preserve_full_outputs.log").open("a", encoding="utf-8") as log:
            log.write(f"[{datetime.now()}] {sid} | ok={ok} | {case_dir}\n")

        if ok:
            print(f"OK: {sid}")
        else:
            print(f"ERRO: {sid}. Veja {case_dir / 'flow.log'}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--summary-only", action="store_true", help="Gera apenas relatório/rankings, sem rerodar casos.")
    parser.add_argument("--dry-run", action="store_true", help="Mostra o que seria preservado, mas não roda OPM Flow.")
    args = parser.parse_args()

    selected_rows, not_ok, ok_by_id = generate_report()

    print("=" * 100)
    print("Relatório final gerado em:")
    print(ANALYSIS_DIR / "ml2_final_report.txt")
    print()
    print("Cenários selecionados para preservação:")
    for r in selected_rows:
        print(f"- {r['tag']}: {r['scenario_id']}")

    if args.summary_only:
        print()
        print("Modo --summary-only: não vou rerodar/preservar casos completos.")
        return

    preserve_selected(selected_rows, dry_run=args.dry_run)

    print("=" * 100)
    print("Finalizado.")
    print(f"Relatório: {ANALYSIS_DIR / 'ml2_final_report.txt'}")
    print(f"Preservados em: {PRESERVE_ROOT}")


if __name__ == "__main__":
    main()
