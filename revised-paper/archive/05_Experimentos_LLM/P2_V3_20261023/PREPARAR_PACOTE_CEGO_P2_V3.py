#!/usr/bin/env python3
"""Monta o pacote cego sem interpretar artefatos ou avaliações de candidatos."""
import hashlib
import json
import secrets
import shutil
from pathlib import Path

BASE = Path(__file__).resolve().parent
STATE = BASE / "ESTADO_EXECUCAO_P2_V3.json"
RUNS = BASE / "runs"
PACKAGE = BASE / "PACOTE_CEGO_P2_V3"
PRIVATE_MAP = BASE / "evaluator_private" / "MAPA_PRIVADO_CANDIDATOS_P2_V3.json"
COMMITMENT = BASE / "COMPROMISSO_MAPA_CANDIDATOS_P2_V3.json"
ARTIFACTS = ("formulacao.md", "solve.py", "model.json", "evidence.json")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, data):
    Path(path).write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n")


def main():
    if PACKAGE.exists() or PRIVATE_MAP.exists() or COMMITMENT.exists():
        raise SystemExit("pacote cego ou mapa privado já existe; não sobrescrever")
    if not STATE.is_file():
        raise SystemExit("estado de campanha ausente")
    state = json.loads(STATE.read_text())
    jobs = state.get("jobs", [])
    if state.get("campaign_state") != "jobs_finished_pending_blind_analysis":
        raise SystemExit("campanha não está pronta para empacotamento cego")
    if len(jobs) != 16 or any(job.get("state") != "finished" for job in jobs):
        raise SystemExit("as 16 sessões finalizadas são pré-requisito")

    source_runs = [job["run_id"] for job in jobs]
    for run_id in source_runs:
        source = RUNS / run_id
        absent = [name for name in ARTIFACTS if not (source / name).is_file()]
        if absent:
            raise SystemExit(f"bundle incompleto em sessão arquivada: {absent}")
        for forbidden in ("auth", "auth.json"):
            if (source / forbidden).exists():
                raise SystemExit(f"artefato proibido no bundle: {forbidden}")

    shuffled = source_runs[:]
    secrets.SystemRandom().shuffle(shuffled)
    PACKAGE.mkdir(mode=0o700)
    manifest_candidates = []
    private_candidates = []
    for ordinal, run_id in enumerate(shuffled, 1):
        candidate_id = f"P2V3-C{ordinal:02d}"
        source = RUNS / run_id
        destination = PACKAGE / candidate_id
        destination.mkdir(mode=0o700)
        hashes = {}
        for name in ARTIFACTS:
            shutil.copy2(source / name, destination / name)
            hashes[name] = sha(destination / name)
        manifest_candidates.append({"candidate_id": candidate_id, "artifact_sha256": hashes})
        private_candidates.append({
            "candidate_id": candidate_id,
            "source_run_id": run_id,
            "artifact_sha256": hashes,
        })

    manifest = {
        "schema": "p2-v3-blind-package-v1",
        "candidate_count": len(manifest_candidates),
        "artifacts_per_candidate": list(ARTIFACTS),
        "candidates": manifest_candidates,
        "source_campaign_state_sha256": sha(STATE),
        "private_evaluations_included": False,
        "condition_map_included": False,
        "opm_data_included": False,
    }
    write(PACKAGE / "PACOTE_CEGO_MANIFESTO.json", manifest)
    private_map = {
        "schema": "p2-v3-private-candidate-map-v1",
        "candidate_count": len(private_candidates),
        "source_campaign_state_sha256": sha(STATE),
        "candidates": private_candidates,
    }
    write(PRIVATE_MAP, private_map)
    write(COMMITMENT, {
        "schema": "p2-v3-private-map-commitment-v1",
        "candidate_count": len(private_candidates),
        "private_map_sha256": sha(PRIVATE_MAP),
        "source_campaign_state_sha256": sha(STATE),
        "condition_map_disclosed": False,
    })
    print(json.dumps({
        "result": "PASS",
        "candidate_count": len(manifest_candidates),
        "artifacts_per_candidate": len(ARTIFACTS),
        "private_evaluations_included": False,
        "condition_map_included": False,
        "opm_data_included": False,
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
