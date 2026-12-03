#!/usr/bin/env python3
"""Gera um snapshot SHA-256 auditável dos quatro casos físicos já existentes.

Não executa Flow, não remove arquivos e não altera os casos.  O manifesto descreve
o estado observado no instante de sua criação; os logs preservam o perfil usado na
execução histórica, enquanto o hash do runner registra sua configuração atual.
"""
import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "03_Modelo_Reduzido"
CASES = {
    "otimo_milp_candidato": BASE / "OPM_NOVAS_SIMULACOES" / "EXECUCAO_UBUNTU_MILP_CANDIDATA_001",
    "robustez_p1": BASE / "OPM_NOVAS_SIMULACOES" / "ROBUSTEZ_LOCAL_MILP_001" / "p1_q3_up_q7_down",
    "robustez_p2": BASE / "OPM_NOVAS_SIMULACOES" / "ROBUSTEZ_LOCAL_MILP_001" / "p2_q6_down_q8_up",
    "robustez_p3": BASE / "OPM_NOVAS_SIMULACOES" / "ROBUSTEZ_LOCAL_MILP_001" / "p3_q6_up_q8_down",
}
PATTERNS = (
    "EGG_MODEL_ECL.DATA", "SCHEDULE_NEW.INC", "ACTIVE.INC", "mDARCY.INC",
    "run_opm_candidate.sh", "verificar_vazoes.sh", "extrair_resultados.py",
    "EGG_MODEL_ECL.SMSPEC", "EGG_MODEL_ECL.UNSMRY", "EGG_MODEL_ECL.ESMRY",
    "EGG_MODEL_ECL.PRT", "EGG_MODEL_ECL.UNRST", "EGG_MODEL_ECL.INIT",
    "EGG_MODEL_ECL.EGRID", "EGG_MODEL_ECL.DBG", "resultados_extraidos.csv",
    "logs/execucao.log", "logs/flow.stdout", "logs/flow.stderr", "monitor_opm.log",
    "verificacao_pre_execucao.log",
)


def fingerprint(path: Path) -> dict:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    stat = path.stat()
    return {
        "path": str(path.relative_to(ROOT)), "bytes": stat.st_size,
        "mtime_iso8601": datetime.fromtimestamp(stat.st_mtime, timezone.utc).isoformat(),
        "sha256": digest.hexdigest(),
    }


def command_output(command: list[str]) -> str | None:
    try:
        return subprocess.check_output(command, text=True, stderr=subprocess.STDOUT).strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def execution_record(case: Path) -> dict:
    path = case / "logs" / "execucao.log"
    if not path.is_file():
        return {"available": False}
    result = {"available": True, "log": fingerprint(path)}
    for line in path.read_text(errors="replace").splitlines():
        match = re.match(r"^(inicio|fim|exit_code|duracao_segundos|cpus|OMP_NUM_THREADS|nice)=(.*)$", line)
        if match:
            result[match.group(1)] = match.group(2)
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    flow = shutil.which("flow")
    cases = {}
    for name, folder in CASES.items():
        files = [fingerprint(folder / item) for item in PATTERNS if (folder / item).is_file()]
        cases[name] = {
            "case_directory": str(folder.relative_to(ROOT)),
            "execution_record": execution_record(folder),
            "files": files,
            "missing_expected_paths": [item for item in PATTERNS if not (folder / item).is_file()],
        }
    manifest = {
        "schema_version": "1.0",
        "manifest_kind": "post_execution_provenance_snapshot",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "hash_method": "sha256",
        "workspace_root": str(ROOT),
        "environment": {
            "hostname": platform.node(), "os": platform.platform(), "kernel": platform.release(),
            "flow_path": flow, "flow_version": command_output([flow, "--version"]) if flow else None,
        },
        "relations": {
            "milp_solution": fingerprint(BASE / "resultado_milp_reduzido.json"),
            "pwl_model": fingerprint(BASE / "fopt_piecewise.json"),
            "physical_summary": fingerprint(BASE / "rodada_noturna" / "validacao_fisica_robustez.csv"),
            "well_summary": fingerprint(BASE / "rodada_noturna" / "pocos_validacao_fisica_robustez.csv"),
        },
        "cases": cases,
        "limitations": [
            "Snapshot criado após as execuções: o hash do runner é seu estado atual; o perfil histórico deve ser lido no execucao.log.",
            "Não há identificador Git disponível neste workspace; hashes substituem essa referência de estado.",
            "Este manifesto não substitui inventário pré-execução para uma nova campanha; ele será exigido antes de cada caso novo.",
        ],
    }
    encoded = json.dumps(manifest, ensure_ascii=False, indent=2, sort_keys=True) + "\n"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(encoded)


if __name__ == "__main__":
    main()
