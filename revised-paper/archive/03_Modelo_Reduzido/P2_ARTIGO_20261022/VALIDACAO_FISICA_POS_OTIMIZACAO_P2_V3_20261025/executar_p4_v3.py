#!/usr/bin/env python3
"""Executa exclusivamente a politica P4 oficial congelada do P2 v3."""

from __future__ import annotations

import json
import platform
import shutil
import sys

import executar_validacao_p2_v3 as common


POLICY = "P4"
EXPECTED_Q = [79.5, 34.5, 59.5, 34.5, 34.5, 115.58717993921569, 147.0, 112.5]
EXPECTED_FOPT = 509075.02524785814
EXPECTED_FWIT = 2159936.0100390087


def main() -> int:
    common.validate_sources()
    reference = json.loads(common.REFERENCE.read_text(encoding="utf-8"))
    payload = reference["policies"][POLICY]
    q = list(map(float, payload["requested"]))

    if q != EXPECTED_Q:
        common.write_json(
            common.OUT / "P4_STOP_INCONSISTENCIA_REFERENCIA.json",
            {"timestamp": common.now(), "expected_q": EXPECTED_Q, "observed_q": q},
        )
        raise RuntimeError("vetor P4 da referencia oficial divergiu; nenhuma simulacao iniciada")
    if float(payload["FOPT"]) != EXPECTED_FOPT or float(payload["FWIT"]) != EXPECTED_FWIT:
        common.write_json(
            common.OUT / "P4_STOP_INCONSISTENCIA_PREVISAO.json",
            {
                "timestamp": common.now(),
                "expected": {"FOPT": EXPECTED_FOPT, "FWIT": EXPECTED_FWIT},
                "observed": {"FOPT": payload["FOPT"], "FWIT": payload["FWIT"]},
            },
        )
        raise RuntimeError("previsoes P4 da referencia oficial divergiram; nenhuma simulacao iniciada")

    case_dir = common.OUT / "casos" / POLICY
    run_dir = common.OUT / "execucoes" / POLICY
    if case_dir.exists() or run_dir.exists():
        raise RuntimeError("artefato P4 ja existe; recusando sobrescrever ou reexecutar")

    blocked = json.loads((common.OUT / "P4_BLOQUEIO.json").read_text(encoding="utf-8"))
    if blocked.get("status") != "BLOCKED_NOT_EXECUTED":
        raise RuntimeError("evidencia do bloqueio anterior ausente ou alterada")

    common.write_json(
        common.OUT / "P4_EXECUCAO_AUTORIZADA.json",
        {
            "timestamp": common.now(),
            "policy": POLICY,
            "authorization_scope": "execute only official frozen P4 v3 and close existing P1-P5 validation",
            "historical_block_preserved": "P4_BLOQUEIO.json",
            "historical_vector_prohibited_as_input": blocked["evidence"]["historical_q"],
            "official_reference": str(common.REFERENCE.relative_to(common.REPO)),
            "official_reference_sha256": common.sha256(common.REFERENCE),
            "official_q": q,
            "predicted_r": list(map(float, payload["realized"])),
            "predicted_FOPT_sm3": float(payload["FOPT"]),
            "predicted_FWIT_sm3": float(payload["FWIT"]),
            "git_head_before": common.git("rev-parse", "HEAD"),
        },
    )
    common.write_json(
        common.OUT / "AMBIENTE_P4.json",
        {
            "timestamp": common.now(),
            "host": platform.node(),
            "platform": platform.platform(),
            "python": sys.version,
            "git_branch": common.git("branch", "--show-current"),
            "git_head_before": common.git("rev-parse", "HEAD"),
            "flow_path": str(common.FLOW),
            "flow_version": common.version_output([str(common.FLOW), "--version"]),
            "mpirun_path": shutil.which("mpirun"),
            "mpirun_version": common.version_output(["mpirun", "--version"]),
            "source_hashes": {str(p.relative_to(common.REPO)): common.sha256(p) for p in common.EXPECTED_SHA},
        },
    )

    staged = common.stage_case(POLICY, payload)
    try:
        result = common.run_case(staged, POLICY)
    except Exception as exc:
        common.write_json(
            common.OUT / "STATUS_EXECUCAO_P4_FALHA.json",
            {"timestamp": common.now(), "policy": POLICY, "status": "FAILED", "error": repr(exc)},
        )
        raise

    common.write_json(
        common.OUT / "STATUS_EXECUCAO.json",
        {
            "timestamp": common.now(),
            "completed": ["P1", "P2", "P3", "P4", "P5"],
            "blocked": {},
            "failed": [],
            "resolved_provenance": {
                "P4": "historical vector remains blocked evidence; official frozen v3 vector executed by explicit authorization",
            },
            "P4_result": {
                "FOPT_OPM_sm3": result["FOPT_OPM_sm3"],
                "FWIT_OPM_sm3": result["FWIT_OPM_sm3"],
            },
        },
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
