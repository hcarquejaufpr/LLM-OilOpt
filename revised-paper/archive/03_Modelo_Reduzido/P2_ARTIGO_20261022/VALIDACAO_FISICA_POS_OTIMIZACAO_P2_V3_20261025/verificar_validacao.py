#!/usr/bin/env python3
"""Verificacoes finais reproduziveis da validacao fisica completa P2 v3."""

from __future__ import annotations

import json
import math
import re
import subprocess
from pathlib import Path


BASE = Path(__file__).resolve().parent
REPO = BASE.parents[2]
REF_PATH = REPO / "05_Experimentos_LLM/P2_V3_20261023/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json"
POLICIES = ("P1", "P2", "P3", "P4", "P5")


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def main() -> int:
    ref = load(REF_PATH)["policies"]
    checks = []

    def check(name: str, passed: bool, evidence) -> None:
        checks.append({"check": name, "passed": bool(passed), "evidence": evidence})

    for policy in POLICIES:
        case = BASE / "casos" / policy
        run = BASE / "execucoes" / policy
        receipt = load(run / "EXECUTION_RECEIPT.json")
        result = load(run / "RESULTADO_OPM.json")
        manifest = load(run / "OUTPUT_MANIFEST.json")
        schedule = (case / "SCHEDULE_NEW.INC").read_text(encoding="utf-8")
        observed_q = [float(x) for x in re.findall(r"'RATE'\s+([-+0-9.eE]+)\s+1\*\s+420/", schedule)[:8]]
        expected_q = list(map(float, ref[policy]["requested"]))
        check(f"{policy}: exit_code zero", receipt["exit_code"] == 0, receipt["exit_code"])
        check(f"{policy}: oito setpoints no schedule", len(observed_q) == 8, observed_q)
        check(
            f"{policy}: schedule reproduz q v3",
            len(observed_q) == 8 and all(a == b for a, b in zip(observed_q, expected_q)),
            {"expected": expected_q, "observed": observed_q},
        )
        required = {"EGG_MODEL_ECL.SMSPEC", "EGG_MODEL_ECL.UNSMRY", "EGG_MODEL_ECL.ESMRY"}
        check(f"{policy}: outputs obrigatorios manifestados", required <= set(manifest), sorted(manifest))
        max_bhp = max(w["WBHP_max_barsa"] for w in result["wells"].values())
        check(f"{policy}: WBHP <= 420 BARSA", max_bhp <= 420.0, max_bhp)
        check(f"{policy}: horizonte 3600 dias", result["horizon_days"] == 3600.0, result["horizon_days"])
        check(f"{policy}: 120 report steps", result["n_report_steps"] == 120, result["n_report_steps"])

    consolidated = load(BASE / "RESULTADOS_CONSOLIDADOS.json")
    expected_metrics = {
        "FOPT_MAE": 3979.8364626356865,
        "FOPT_RMSE": 5661.445400811384,
        "FWIT_MAE": 12897.726861587586,
        "FWIT_RMSE": 15563.647140018857,
    }
    actual_metrics = {
        "FOPT_MAE": consolidated["metrics_P1_P5"]["FOPT_sm3"]["MAE"],
        "FOPT_RMSE": consolidated["metrics_P1_P5"]["FOPT_sm3"]["RMSE"],
        "FWIT_MAE": consolidated["metrics_P1_P5"]["FWIT_sm3"]["MAE"],
        "FWIT_RMSE": consolidated["metrics_P1_P5"]["FWIT_sm3"]["RMSE"],
    }
    check(
        "metricas coincidem com recomputacao independente Fisher",
        all(math.isclose(actual_metrics[k], v, rel_tol=0.0, abs_tol=1e-9) for k, v in expected_metrics.items()),
        {"expected": expected_metrics, "actual": actual_metrics},
    )

    expected_order = ["P1", "P2", "P3", "P4", "P5"]

    check(
        "cinco politicas fisicamente consolidadas",
        consolidated["scope"]["completed"] == expected_order
        and consolidated["scope"]["blocked"] == [],
        {
            "completed": consolidated["scope"]["completed"],
            "blocked": consolidated["scope"]["blocked"],
        },
    )

    check(
        "ranking FOPT P1-P5 preservado",
        consolidated["ranking_P1_P5"]["FOPT_OPM"] == expected_order
        and consolidated["ranking_P1_P5"]["FOPT_preserved"],
        consolidated["ranking_P1_P5"]["FOPT_OPM"],
    )

    check(
        "ranking FWIT P1-P5 preservado",
        consolidated["ranking_P1_P5"]["FWIT_OPM"] == expected_order
        and consolidated["ranking_P1_P5"]["FWIT_preserved"],
        consolidated["ranking_P1_P5"]["FWIT_OPM"],
    )

    check(
        "P3 menor que P4 menor que P5 em FOPT e FWIT",
        consolidated["ranking_P1_P5"]["P3_lt_P4_lt_P5_FOPT"]
        and consolidated["ranking_P1_P5"]["P3_lt_P4_lt_P5_FWIT"],
        {
            "FOPT": consolidated["ranking_P1_P5"]["P3_lt_P4_lt_P5_FOPT"],
            "FWIT": consolidated["ranking_P1_P5"]["P3_lt_P4_lt_P5_FWIT"],
        },
    )

    check(
        "trade-off P1-P5 completo e nao dominado",
        consolidated["tradeoff_P1_P5"]["all_five_nondominated"]
        and consolidated["tradeoff_P1_P5"]["assessment"] == "PRESERVED",
        consolidated["tradeoff_P1_P5"],
    )

    blocked = load(BASE / "P4_BLOQUEIO.json")
    authorization = load(BASE / "P4_EXECUCAO_AUTORIZADA.json")
    check(
        "P4 historico preservado e P4 v3 autorizado separadamente",
        blocked["status"] == "BLOCKED_NOT_EXECUTED"
        and authorization["official_q"] == list(map(float, ref["P4"]["requested"])),
        {"blocked": blocked["status"], "official_q": authorization["official_q"]},
    )

    frozen_diff = subprocess.run(
        ["git", "-C", str(REPO), "diff", "--quiet", "665ec2c", "--", "05_Experimentos_LLM/P2_V3_20261023"],
        check=False,
    ).returncode
    check("arvore congelada P2 v3 inalterada vs 665ec2c", frozen_diff == 0, frozen_diff)
    historical_diff = subprocess.run(
        ["git", "-C", str(REPO), "diff", "--quiet", "--", "03_Modelo_Reduzido/P2_ARTIGO_20261022/VALIDACAO_OPM_P1_P5_20261023"],
        check=False,
    ).returncode
    check("validacao historica inalterada", historical_diff == 0, historical_diff)

    report = {
        "status": "PASS" if all(c["passed"] for c in checks) else "FAIL",
        "checks_total": len(checks),
        "checks_passed": sum(c["passed"] for c in checks),
        "checks": checks,
    }
    (BASE / "VERIFICACAO_FINAL.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
