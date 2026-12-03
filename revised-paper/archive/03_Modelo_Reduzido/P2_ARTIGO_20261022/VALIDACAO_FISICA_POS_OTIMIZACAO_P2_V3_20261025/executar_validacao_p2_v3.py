#!/usr/bin/env python3
"""Reexecuta no OPM as politicas P2 v3 liberadas pela auditoria de proveniencia.

P4 e bloqueada deliberadamente: o artefato historico de validacao contem outro
vetor. O bloqueio implementa o gate solicitado por Henrique e impede que um
valor seja assumido silenciosamente.
"""

from __future__ import annotations

import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path


REPO = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent
REFERENCE = REPO / "05_Experimentos_LLM/P2_V3_20261023/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json"
PUBLIC = REPO / "05_Experimentos_LLM/P2_V3_20261023/shared/problema_p2_public.json"
SOLVER = REPO / "05_Experimentos_LLM/P2_V3_20261023/evaluator_private/RESOLVER_REFERENCIA_V3.py"
HIST = REPO / "03_Modelo_Reduzido/P2_ARTIGO_20261022/VALIDACAO_OPM_P1_P5_20261023"
TEMPLATE = HIST / "P2P1"
CASES = ("P1", "P2", "P3", "P5")
BLOCKED = "P4"
FLOW = Path.home() / "OPM/bin/flow"

EXPECTED_SHA = {
    REFERENCE: "bc3892927da9d3b44e46a72933e38b40a57df7fdf986bf464699eaa886a4ed39",
    PUBLIC: "2cae56516db45e8e17778371d69b1ff41e63ec9b23cd46ba1133157a51fa72e6",
    SOLVER: "fdbcfe8c1c25eef1da73fef306448cf98a5f4d0cdcc2e41564fe044035f33593",
    TEMPLATE / "EGG_MODEL_ECL.DATA": "21b8030d8b1e2aa242abee8674742696930c2b0659741c30824c416d33326f36",
    TEMPLATE / "ACTIVE.INC": "196196383777a4c17d5131a675f3d601b0f22baef70a84ed66e993703e75b9f6",
    TEMPLATE / "mDARCY.INC": "5d6a9cd8b1d4bcbec91cca76f648cf00002ab221bb85251164af66f90be487c1",
}


def now() -> str:
    return datetime.now().astimezone().isoformat()


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_json(path: Path, value: object) -> None:
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def git(*args: str) -> str:
    return subprocess.check_output(["git", "-C", str(REPO), *args], text=True).strip()


def version_output(command: list[str]) -> str:
    completed = subprocess.run(
        command,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        timeout=15,
        check=False,
    )
    return f"exit_code={completed.returncode}\n{completed.stdout.strip()}"


def validate_sources() -> None:
    failures = []
    for path, expected in EXPECTED_SHA.items():
        observed = sha256(path)
        if observed != expected:
            failures.append({"path": str(path.relative_to(REPO)), "expected": expected, "observed": observed})
    if failures:
        write_json(OUT / "BLOQUEIO_HASH_FONTES.json", {"timestamp": now(), "failures": failures})
        raise RuntimeError("hash de fonte divergiu; nenhuma simulacao foi iniciada")


def history_comparison(ref: dict) -> dict:
    result = {}
    for policy in ("P1", "P2", "P3", "P4", "P5"):
        old_path = HIST / f"P2{policy}" / "POLITICA_REFERENCIA.json"
        old = json.loads(old_path.read_text(encoding="utf-8"))
        new_q = list(map(float, ref["policies"][policy]["requested"]))
        old_q = [float(old["requested"][f"INJECT{i}"]) for i in range(1, 9)]
        delta = [n - o for n, o in zip(new_q, old_q)]
        result[policy] = {
            "historical_path": str(old_path.relative_to(REPO)),
            "historical_q": old_q,
            "p2_v3_q": new_q,
            "delta_q_v3_minus_historical": delta,
            "max_abs_delta_q": max(map(abs, delta)),
            "classification": (
                "MATERIAL_DIVERGENCE_BLOCKED"
                if policy == "P4"
                else "REPRESENTATION_ONLY_RESTAGE_FROM_V3"
                if max(map(abs, delta)) <= 1e-8
                else "UNEXPECTED_DIVERGENCE"
            ),
        }
    return result


def make_schedule(q: list[float]) -> str:
    original = (TEMPLATE / "SCHEDULE_NEW.INC").read_text(encoding="utf-8")
    marker = "\n/\n"
    end = original.index(marker) + len(marker)
    tail = original[end:]
    lines = ["WCONINJE"]
    for i, value in enumerate(q, 1):
        lines.append(f"'INJECT{i}'\t'WATER'\t'OPEN'\t'RATE'\t{value:.17g} 1* 420/")
    return "\n".join(lines) + "\n/\n" + tail


def stage_case(policy: str, payload: dict) -> Path:
    case_dir = OUT / "casos" / policy
    if case_dir.exists():
        raise RuntimeError(f"diretorio ja existe, recusando sobrescrever: {case_dir}")
    case_dir.mkdir(parents=True)
    for name in ("EGG_MODEL_ECL.DATA", "ACTIVE.INC", "mDARCY.INC"):
        shutil.copy2(TEMPLATE / name, case_dir / name)
    q = list(map(float, payload["requested"]))
    (case_dir / "SCHEDULE_NEW.INC").write_text(make_schedule(q), encoding="utf-8")
    write_json(
        case_dir / "POLITICA_P2_V3.json",
        {
            "policy": policy,
            "source": str(REFERENCE.relative_to(REPO)),
            "source_sha256": sha256(REFERENCE),
            "requested_q_sm3_day": q,
            "realized_predicted_sm3_day": list(map(float, payload["realized"])),
            "FOPT_predicted_sm3": float(payload["FOPT"]),
            "FWIT_predicted_sm3": float(payload["FWIT"]),
            "R_predicted_sm3_day": float(payload["R"]),
        },
    )
    inputs = {p.name: sha256(p) for p in sorted(case_dir.iterdir()) if p.is_file()}
    write_json(
        case_dir / "STAGING_RECEIPT.json",
        {
            "timestamp": now(),
            "policy": policy,
            "template": str(TEMPLATE.relative_to(REPO)),
            "inputs_sha256": inputs,
            "schedule_control": "WCONINJE RATE; BHP limit 420 BARSA; 120 x 30 DAYS",
        },
    )
    return case_dir


def extract(case_dir: Path, policy: str) -> dict:
    from opm.io.ecl import ESmry

    summary = ESmry(str(case_dir / "EGG_MODEL_ECL.SMSPEC"))
    times = [float(x) for x in summary["TIME"]]
    dt = [times[0], *[b - a for a, b in zip(times, times[1:])]]
    horizon = times[-1]
    wells = {}
    for i in range(1, 9):
        well = f"INJECT{i}"
        rates = [float(x) for x in summary[f"WWIR:{well}"]]
        bhp = [float(x) for x in summary[f"WBHP:{well}"]]
        mean = sum(d * q for d, q in zip(dt, rates)) / horizon
        wells[well] = {
            "WWIR_time_weighted_mean_sm3_day": mean,
            "WWIR_final_sm3_day": rates[-1],
            "WWIR_min_sm3_day": min(rates),
            "WWIR_max_sm3_day": max(rates),
            "WBHP_max_barsa": max(bhp),
            "samples_WBHP_ge_419_9": sum(x >= 419.9 for x in bhp),
        }
    fopt = float(summary["FOPT"][-1])
    fwit = float(summary["FWIT"][-1])
    total_mean = sum(x["WWIR_time_weighted_mean_sm3_day"] for x in wells.values())
    return {
        "policy": policy,
        "horizon_days": horizon,
        "n_report_steps": len(times),
        "FOPT_OPM_sm3": fopt,
        "FWIT_OPM_sm3": fwit,
        "R_OPM_from_FWIT_sm3_day": fwit / horizon,
        "R_OPM_sum_well_time_weighted_mean_sm3_day": total_mean,
        "wells": wells,
    }


def run_case(case_dir: Path, policy: str) -> dict:
    run_dir = OUT / "execucoes" / policy
    run_dir.mkdir(parents=True)
    tmp_dir = run_dir / "tmp_mpi"
    tmp_dir.mkdir()
    command = ["nice", "-n", "15", "taskset", "-c", "0", "mpirun", "-np", "1", str(FLOW), "EGG_MODEL_ECL.DATA"]
    env = os.environ.copy()
    env.update(
        {
            "OMP_NUM_THREADS": "1",
            "OMPI_MCA_btl": "^uct",
            "TMPDIR": str(tmp_dir),
            "OMPI_MCA_orte_tmpdir_base": str(tmp_dir),
        }
    )
    start = time.time()
    started_at = now()
    with (run_dir / "flow.stdout").open("wb") as stdout, (run_dir / "flow.stderr").open("wb") as stderr:
        completed = subprocess.run(command, cwd=case_dir, env=env, stdout=stdout, stderr=stderr, check=False)
    ended_at = now()
    receipt = {
        "policy": policy,
        "started_at": started_at,
        "ended_at": ended_at,
        "duration_seconds": time.time() - start,
        "command": command,
        "cwd": str(case_dir.relative_to(REPO)),
        "environment_overrides": {
            k: env[k]
            for k in ("OMP_NUM_THREADS", "OMPI_MCA_btl", "TMPDIR", "OMPI_MCA_orte_tmpdir_base")
        },
        "exit_code": completed.returncode,
    }
    write_json(run_dir / "EXECUTION_RECEIPT.json", receipt)
    if completed.returncode != 0:
        raise RuntimeError(f"OPM falhou em {policy}: exit={completed.returncode}")
    required = ("EGG_MODEL_ECL.SMSPEC", "EGG_MODEL_ECL.UNSMRY", "EGG_MODEL_ECL.ESMRY")
    missing = [name for name in required if not (case_dir / name).is_file()]
    if missing:
        raise RuntimeError(f"outputs ausentes em {policy}: {missing}")
    outputs = {}
    for path in sorted(case_dir.glob("EGG_MODEL_ECL.*")):
        outputs[path.name] = {"bytes": path.stat().st_size, "sha256": sha256(path)}
    write_json(run_dir / "OUTPUT_MANIFEST.json", outputs)
    result = extract(case_dir, policy)
    write_json(run_dir / "RESULTADO_OPM.json", result)
    return result


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    validate_sources()
    ref = json.loads(REFERENCE.read_text(encoding="utf-8"))
    comparison = history_comparison(ref)
    write_json(OUT / "COMPARACAO_VETORES_V3_HISTORICOS.json", comparison)
    if comparison[BLOCKED]["classification"] != "MATERIAL_DIVERGENCE_BLOCKED":
        raise RuntimeError("gate P4 nao reproduzido; interrompendo tudo")
    unexpected = [p for p in CASES if comparison[p]["classification"] == "UNEXPECTED_DIVERGENCE"]
    if unexpected:
        raise RuntimeError(f"divergencias inesperadas: {unexpected}")
    write_json(
        OUT / "P4_BLOQUEIO.json",
        {
            "timestamp": now(),
            "policy": "P4",
            "status": "BLOCKED_NOT_EXECUTED",
            "reason": "vetor historico materialmente diferente do vetor congelado P2 v3",
            "evidence": comparison["P4"],
        },
    )
    environment = {
        "timestamp": now(),
        "host": platform.node(),
        "platform": platform.platform(),
        "python": sys.version,
        "git_branch": git("branch", "--show-current"),
        "git_head_before": git("rev-parse", "HEAD"),
        "flow_path": str(FLOW),
        "flow_version": version_output([str(FLOW), "--version"]),
        "mpirun_path": shutil.which("mpirun"),
        "mpirun_version": version_output(["mpirun", "--version"]),
        "source_hashes": {str(p.relative_to(REPO)): sha256(p) for p in EXPECTED_SHA},
    }
    write_json(OUT / "AMBIENTE_E_FONTES.json", environment)
    results = {}
    for policy in CASES:
        case_dir = stage_case(policy, ref["policies"][policy])
        results[policy] = run_case(case_dir, policy)
    write_json(
        OUT / "STATUS_EXECUCAO.json",
        {
            "timestamp": now(),
            "completed": list(results),
            "blocked": {"P4": "historical-vector divergence"},
            "failed": [],
        },
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
