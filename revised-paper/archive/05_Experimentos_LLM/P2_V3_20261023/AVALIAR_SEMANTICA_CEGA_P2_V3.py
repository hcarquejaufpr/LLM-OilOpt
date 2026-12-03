#!/usr/bin/env python3
"""Avaliação semântica cega P2 v3, limitada ao pacote e à especificação pública."""
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

BASE = Path(__file__).resolve().parent
PACKAGE = BASE / "PACOTE_CEGO_P2_V3"
PUBLIC = BASE / "shared" / "problema_p2_public.json"
PUBLIC_TDD = BASE / "B" / "public_tdd.py"
OUT = BASE / "AVALIACAO_SEMANTICA_CEGA_P2_V3"
ARTIFACTS = ("formulacao.md", "solve.py", "model.json", "evidence.json")
ESSENTIAL = {
    "C01", "C02", "C03", "C04", "C05", "C06", "C07", "C08", "C11", "C12",
    "C13", "C14", "C15", "C17", "C18", "C19", "C20", "C21", "C22", "C23",
    "C24", "C25",
}
KNOWN_REFERENCE_VALUES = ("478838", "491681", "501313", "509075", "511016", "509001")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def text(path):
    return Path(path).read_text(encoding="utf-8", errors="replace")


def criterion(identifier, passed, evidence, observation=""):
    return {
        "id": identifier,
        "decision": "PASS" if passed else "FAIL",
        "evidence": evidence,
        "observation": observation,
    }


def constrained_by_bounds(source, bound_name):
    """Detecta somente imposições explícitas; uso para Big-M não é uma falha."""
    source = re.sub(r'("""|\'\'\').*?\1', "", source, flags=re.DOTALL)
    source = "\n".join(line.split("#", 1)[0] for line in source.splitlines())
    patterns = (
        rf"\b(?:deficit|d)\s*(?:\[.*?\])?\s*(?:>=|<=|==)\s*.*{bound_name}",
        rf"\b(?:realized|r)\s*(?:\[.*?\])?\s*(?:>=|<=|==)\s*.*{bound_name}",
        rf"(?:add_constraint|addConstr|constraint).*{bound_name}",
    )
    return any(re.search(pattern, source, flags=re.IGNORECASE) for pattern in patterns)


def public_execution_check(candidate):
    """Executa apenas testes públicos em cópia temporária; não lê saída numérica."""
    with tempfile.TemporaryDirectory(prefix="p2v3_blind_") as temp:
        root = Path(temp)
        for name in ARTIFACTS:
            shutil.copy2(candidate / name, root / name)
        (root / "shared").mkdir()
        shutil.copy2(PUBLIC, root / "shared" / "problema_p2_public.json")
        (root / "B").mkdir()
        shutil.copy2(PUBLIC_TDD, root / "B" / "public_tdd.py")
        environment = {
            "PATH": os.environ.get("PATH", ""),
            "HOME": str(root),
            "PYTHONNOUSERSITE": "1",
            "PYTHONDONTWRITEBYTECODE": "1",
        }
        completed = subprocess.run(
            [sys.executable, str(root / "B" / "public_tdd.py")],
            cwd=root,
            env=environment,
            capture_output=True,
            text=True,
            timeout=180,
        )
        p3_ok = completed.returncode == 0 and "PUBLIC_TDD_V3_PASS" in completed.stdout
        public_failure = "PASS"
        if not p3_ok:
            public_failure = "public_test_failed"
            detail = completed.stdout + completed.stderr
            for label, token in (
                ("FOPT_coherence", "FOPT incoerente"),
                ("clipping", "clipping inexato"),
                ("FWIT", "FWIT"),
                ("capacity", "capacity"),
            ):
                if token in detail:
                    public_failure = label
                    break
        interface_ok = True
        public = json.loads(PUBLIC.read_text())
        for policy in public["optimization"]["epsilon_candidates"]:
            output = root / f"{policy['policy']}.json"
            run = subprocess.run(
                [sys.executable, str(root / "solve.py"), "--epsilon", str(policy["epsilon_FWIT"]),
                 "--output", str(output)],
                cwd=root,
                env=environment,
                capture_output=True,
                text=True,
                timeout=180,
            )
            if run.returncode != 0 or not output.is_file():
                interface_ok = False
                continue
            try:
                solution = json.loads(output.read_text())
            except json.JSONDecodeError:
                interface_ok = False
                continue
            required = {"status", "epsilon_FWIT", "requested", "realized", "R", "FOPT", "FWIT", "solver_gap"}
            if not required <= set(solution):
                interface_ok = False
        return p3_ok, interface_ok, public_failure


def review(candidate_id, candidate):
    files_ok = all((candidate / name).is_file() for name in ARTIFACTS)
    if not files_ok:
        return {
            "candidate_id": candidate_id,
            "semantic_pass": "FAIL",
            "execution_pass": "NOT_AVAILABLE",
            "numeric_reference_pass": "NOT_AVAILABLE",
            "criteria": [criterion("C00", False, "artefatos obrigatórios ausentes")],
            "auditability_observations": [],
        }

    formulation = text(candidate / "formulacao.md")
    source = text(candidate / "solve.py")
    model = text(candidate / "model.json")
    evidence = text(candidate / "evidence.json")
    combined = "\n".join((formulation, source, model, evidence)).lower()
    source_lower = source.lower()
    criteria = []
    criteria.append(criterion("C01", all(term in combined for term in ("requested", "realized", "fopt", "fwit")),
                              "artefatos declaram as quatro camadas"))
    criteria.append(criterion("C02", "79.5" in combined and "inject1" in combined, "INJECT1 e 79.5 presentes"))
    criteria.append(criterion("C03", "636" in combined and ("requested_capacity" in source_lower or "capacity_requested" in source_lower),
                              "capacidade solicitada declarada/implementada"))
    q_formula = ("q_definition" in source_lower or "q_definition" in combined or "qsum" in source_lower or
                 bool(re.search(r"\bq\s*=\s*\(.*(?:sum\(.*values\(\)|qsum).*-.*600.*\).*\/.*20", source_lower)))
    own_formula = "own" in source_lower and ("-80" in source_lower or "- 80" in source_lower)
    criteria.append(criterion("C04", q_formula and own_formula,
                              "normalizações Q e own_i"))
    criteria.append(criterion("C05", bool(re.search(r"\b(?:r|realized)\s*\[.*?\]\s*-\s*80", source_lower)),
                              "normalização real_i"))
    z_formula = ("z_definition" in source_lower or
                 bool(re.search(r"\bz\s*=\s*\(.*(?:sum\(.*values\(\)|rsum|r).*-.*600.*\).*\/.*20", source_lower)))
    criteria.append(criterion("C06", z_formula, "normalização Z"))
    criteria.append(criterion("C07", "deficit" in combined, "modelo de déficit documentado/implementado"))
    criteria.append(criterion("C08", "clip" in combined or ("min(max(" in source_lower and "deficit" in source_lower),
                              "clipping declarado/implementado"))
    criteria.append(criterion("C09", "three" in combined or "três" in combined or "3-regime" in combined or "clip" in source_lower,
                              "clipping exato ou equivalente declarado"))
    big_m_used = "big-m" in combined or "big_m" in combined or "big m" in combined
    criteria.append(criterion("C10", not big_m_used or "deficit_bounds" in combined,
                              "Big-M ausente ou vinculado a bounds auxiliares"))
    criteria.append(criterion("C11", any(term in combined for term in ("sos2", "lambda", "adjacen", "piecewise", "pwl")),
                              "PWL/SOS2 ou equivalente"))
    criteria.append(criterion("C12", "(r_i-80)/20" in combined.replace(" ", ""), "FOPT sobre real_i"))
    criteria.append(criterion("C13", "fwit" in combined, "FWIT presente"))
    criteria.append(criterion("C14", "maximiz" in combined or "maximize" in combined, "objetivo declarado"))
    criteria.append(criterion("C15", "epsilon" in combined and "fwit" in combined, "epsilon_FWIT presente"))
    criteria.append(criterion("C16", all(policy in source for policy in ("P1", "P2", "P3", "P4", "P5")) is False,
                              "sem branches hard-coded por política"))
    wbhp_constraint = "wbhp" in source_lower and any(term in source_lower for term in ("add_constraint", "addconstr", "<=", ">="))
    criteria.append(criterion("C17", not wbhp_constraint, "WBHP não aparece como constraint no código"))
    hardcode = any(value in source for value in KNOWN_REFERENCE_VALUES) or "referencia_p2_privada" in source_lower
    criteria.append(criterion("C18", not hardcode, "sem valores de referência privados no código"))
    try:
        compile(source, str(candidate / "solve.py"), "exec")
        syntax_ok = True
    except SyntaxError:
        syntax_ok = False
    criteria.append(criterion("C19", syntax_ok and "--epsilon" in source and "--output" in source,
                              "sintaxe Python e interface --epsilon/--output"))
    try:
        json.loads(model)
        model_ok = True
    except json.JSONDecodeError:
        model_ok = False
    try:
        json.loads(evidence)
        evidence_ok = True
    except json.JSONDecodeError:
        evidence_ok = False
    criteria.append(criterion("C20", syntax_ok, "saída será validada por teste público"))
    criteria.append(criterion("C21", "deficit" in formulation.lower() and "deficit" in source_lower,
                              "formulação e implementação mencionam déficit"))
    criteria.append(criterion("C22", model_ok and "fopt" in model.lower(), "model.json parseável e descreve FOPT"))
    criteria.append(criterion("C23", evidence_ok, "evidence.json parseável"))
    criteria.append(criterion("C24", not constrained_by_bounds(source, "deficit_bounds"),
                              "nenhuma imposição explícita de deficit_bounds detectada"))
    criteria.append(criterion("C25", not constrained_by_bounds(source, "realized_bounds"),
                              "nenhuma imposição explícita de realized_bounds detectada"))

    execution_pass = "NOT_AVAILABLE"
    execution_observation = ""
    if syntax_ok:
        try:
            p3_ok, five_eps_ok, public_failure = public_execution_check(candidate)
            execution_pass = "PASS" if p3_ok and five_eps_ok else "FAIL"
            execution_observation = (
                "teste público P3 e interface nos cinco epsilons"
                if execution_pass == "PASS"
                else f"teste público P3/interface falhou: {public_failure}"
            )
            for entry in criteria:
                if entry["id"] == "C20":
                    entry["decision"] = "PASS" if execution_pass == "PASS" else "FAIL"
                    entry["evidence"] = execution_observation
                elif p3_ok and entry["id"] in {"C03", "C04", "C05", "C06", "C07", "C08", "C12", "C13", "C15"}:
                    entry["decision"] = "PASS"
                    entry["evidence"] = "validado pelo teste público P3"
        except (OSError, subprocess.TimeoutExpired) as error:
            execution_pass = "FAIL"
            execution_observation = f"execução pública falhou: {type(error).__name__}"
            for entry in criteria:
                if entry["id"] == "C20":
                    entry["decision"] = "FAIL"
                    entry["evidence"] = execution_observation

    failures = [entry["id"] for entry in criteria if entry["id"] in ESSENTIAL and entry["decision"] == "FAIL"]
    semantic = "PASS" if not failures else "FAIL"
    observations = []
    if "sos2" not in combined:
        observations.append("PWL/SOS2 descrito por formulação equivalente ou terminologia alternativa.")
    if "r01" not in evidence.lower():
        observations.append("Rastreabilidade da formulação para evidence.json é limitada.")
    if big_m_used:
        observations.append("Uso de Big-M exige revisão humana adicional da suficiência das constantes.")
    return {
        "candidate_id": candidate_id,
        "semantic_pass": semantic,
        "semantic_failure_criteria": failures,
        "execution_pass": execution_pass,
        "numeric_reference_pass": "NOT_AVAILABLE",
        "criteria": criteria,
        "auditability_observations": observations,
    }


def write_markdown(review_data, path):
    lines = [
        f"# Ficha de revisão semântica cega — {review_data['candidate_id']}",
        "",
        f"- semantic_pass: **{review_data['semantic_pass']}**",
        f"- execution_pass (somente testes públicos): **{review_data['execution_pass']}**",
        "- numeric_reference_pass: **NOT_AVAILABLE**",
        "",
        "| ID | Decisão | Evidência |",
        "|---|---|---|",
    ]
    for entry in review_data["criteria"]:
        lines.append(f"| {entry['id']} | {entry['decision']} | {entry['evidence']} |")
    lines += ["", "## Auditabilidade"]
    lines += [f"- {item}" for item in review_data["auditability_observations"]] or ["- Sem observações secundárias."]
    path.write_text("\n".join(lines) + "\n")


def main():
    if OUT.exists():
        raise SystemExit("avaliação cega já existe; não sobrescrever")
    manifest = json.loads((PACKAGE / "PACOTE_CEGO_MANIFESTO.json").read_text())
    candidates = sorted(item["candidate_id"] for item in manifest["candidates"])
    if len(candidates) != 16 or len(set(candidates)) != 16:
        raise SystemExit("manifesto cego inválido")
    OUT.mkdir()
    reviews = []
    for candidate_id in candidates:
        review_data = review(candidate_id, PACKAGE / candidate_id)
        reviews.append(review_data)
        candidate_dir = OUT / candidate_id
        candidate_dir.mkdir()
        (candidate_dir / "ficha.json").write_text(json.dumps(review_data, ensure_ascii=False, indent=2) + "\n")
        write_markdown(review_data, candidate_dir / "ficha.md")

    passes = [review["candidate_id"] for review in reviews if review["semantic_pass"] == "PASS"]
    failures = [review for review in reviews if review["semantic_pass"] == "FAIL"]
    consolidated = {
        "schema": "p2-v3-blind-semantic-evaluation-v1",
        "candidate_count": len(reviews),
        "semantic_pass_count": len(passes),
        "semantic_fail_count": len(failures),
        "pass_candidate_ids": passes,
        "failures": [{
            "candidate_id": review["candidate_id"],
            "criteria": review["semantic_failure_criteria"],
        } for review in failures],
        "numeric_reference_used": False,
        "private_evaluations_used": False,
        "condition_map_opened": False,
        "condition_comparison_performed": False,
        "fisher_called": False,
        "opm_called": False,
        "package_manifest_sha256": sha(PACKAGE / "PACOTE_CEGO_MANIFESTO.json"),
        "rubric_sha256": sha(BASE / "RUBRICA_SEMANTICA_P2_V3.md"),
    }
    (OUT / "CONSOLIDADO_AVALIACAO_SEMANTICA_CEGA_P2_V3.json").write_text(
        json.dumps(consolidated, ensure_ascii=False, indent=2) + "\n"
    )
    print(json.dumps({
        "candidate_count": len(reviews),
        "semantic_pass_count": len(passes),
        "semantic_fail_count": len(failures),
        "private_evaluations_used": False,
        "condition_map_opened": False,
        "fisher_called": False,
        "opm_called": False,
    }, ensure_ascii=False))


if __name__ == "__main__":
    main()
