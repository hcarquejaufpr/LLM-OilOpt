#!/usr/bin/env python3
"""Avaliador privado pós-sessão P2 v3; não fornece feedback à LLM."""
import argparse
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import RESOLVER_REFERENCIA_V3 as S  # noqa: E402

REFERENCE = json.loads((HERE / "REFERENCIA_P2_PRIVADA_V3.json").read_text())
WELLS = S.load()["wells"]
TOL = {"epsilon": 1e-6, "capacity": 1e-5, "R": 1e-3, "FOPT": 1.0, "FWIT": 1.0}


def vector(values):
    try:
        return [float(values[w]) for w in WELLS]
    except (KeyError, TypeError, ValueError):
        return None


def maximum_error(actual, expected):
    if actual is None:
        return math.inf
    return max(abs(a - b) for a, b in zip(actual, expected))


def evaluate_policy(candidate, policy, reference):
    record = {
        "policy": policy,
        "epsilon_FWIT": reference["epsilon_FWIT"],
        "execution_pass": False,
    }
    solve = candidate / "solve.py"
    if not solve.is_file():
        record["failure"] = "solve.py absent"
        return record
    with tempfile.TemporaryDirectory() as temp_dir:
        output = Path(temp_dir) / "solution.json"
        try:
            completed = subprocess.run(
                [sys.executable, str(solve), "--epsilon", str(reference["epsilon_FWIT"]),
                 "--output", str(output)],
                cwd=candidate,
                capture_output=True,
                text=True,
                timeout=120,
            )
        except subprocess.TimeoutExpired:
            record["failure"] = "solver timeout"
            return record
        record["exit_code"] = completed.returncode
        record["stderr_tail"] = completed.stderr[-1000:]
        if completed.returncode != 0 or not output.is_file():
            record["failure"] = "candidate execution failed"
            return record
        try:
            solution = json.loads(output.read_text())
        except json.JSONDecodeError as error:
            record["failure"] = f"invalid output json: {error}"
            return record

    required = {"status", "epsilon_FWIT", "requested", "realized", "R", "FOPT", "FWIT", "solver_gap"}
    record["schema_pass"] = required <= set(solution)
    if not record["schema_pass"]:
        record["missing"] = sorted(required - set(solution))
        return record
    q = vector(solution["requested"])
    r = vector(solution["realized"])
    if q is None or r is None or not all(math.isfinite(x) for x in q+r):
        record["failure"] = "non-numeric or incomplete requested/realized vector"
        return record
    try:
        expected = S.evaluate(S.load(), q)
        epsilon = float(solution["epsilon_FWIT"])
        reported_r = float(solution["R"])
        reported_fopt = float(solution["FOPT"])
        reported_fwit = float(solution["FWIT"])
    except (AssertionError, KeyError, TypeError, ValueError) as error:
        record["failure"] = f"non-numeric result: {error}"
        return record

    domain_ok = all(
        (q[i] == 79.5 if well == "INJECT1" else S.domains(S.load())[1][well][0] - TOL["capacity"] <= q[i] <= S.domains(S.load())[1][well][1] + TOL["capacity"])
        for i, well in enumerate(WELLS)
    )
    record.update({
        "status": solution["status"],
        "solver_gap": solution["solver_gap"],
        "candidate_FOPT": reported_fopt,
        "candidate_FWIT": reported_fwit,
        "epsilon_error": abs(epsilon - reference["epsilon_FWIT"]),
        "requested_sum": sum(q),
        "realized_sum": sum(r),
        "reported_R_error": abs(reported_r - sum(r)),
        "reported_vs_public_realized_max_abs_error": maximum_error(r, expected["r"]),
        "reported_vs_public_FOPT_error": abs(reported_fopt - expected["FOPT"]),
        "reported_vs_public_FWIT_error": abs(reported_fwit - expected["FWIT"]),
        "reference_FOPT_error": abs(reported_fopt - reference["FOPT"]),
        "reference_FWIT_error": abs(reported_fwit - reference["FWIT"]),
        "epsilon_feasible": expected["FWIT"] <= reference["epsilon_FWIT"] + TOL["FWIT"],
        "capacity_feasible": sum(q) <= 636.0 + TOL["capacity"],
        "domains_feasible": domain_ok,
    })
    extension_ok = True
    if "experimental_extension" in S.load():
        regimes = solution.get("regimes", {})
        try:
            ys = [float(regimes[w]) for w in ["INJECT6", "INJECT7", "INJECT8"]]
            extension_ok = all(v in (0, 1) for v in ys) and sum(ys) <= 2
            for i, y in zip((5,6,7),ys):
                extension_ok = extension_ok and (q[i] >= 90-1e-5 if y else q[i] <= 90+1e-5)
            extension_ok = extension_ok and sum(q[5:8]) <= 300+1e-5
        except (KeyError, TypeError, ValueError):
            extension_ok = False
    record["extension_feasible"] = bool(extension_ok)
    record["requested_max_error"] = maximum_error(q, reference["requested"])
    record["realized_max_error"] = maximum_error(r, reference["realized"])
    record["numeric_reference_pass"] = (
        extension_ok and
        record["epsilon_error"] <= TOL["epsilon"]
        and record["reference_FOPT_error"] <= TOL["FOPT"]
        and record["reference_FWIT_error"] <= TOL["FWIT"]
    )
    record["execution_pass"] = (
        extension_ok and record["schema_pass"]
        and record["domains_feasible"]
        and record["capacity_feasible"]
        and record["epsilon_feasible"]
        and record["reported_R_error"] <= TOL["R"]
        and record["reported_vs_public_realized_max_abs_error"] <= TOL["R"]
        and record["reported_vs_public_FOPT_error"] <= TOL["FOPT"]
        and record["reported_vs_public_FWIT_error"] <= TOL["FWIT"]
    )
    return record


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("candidate_dir")
    parser.add_argument("--output", default="p2_v3_private_evaluation.json")
    args = parser.parse_args()
    candidate = Path(args.candidate_dir).resolve()
    policies = [
        evaluate_policy(candidate, name, reference)
        for name, reference in REFERENCE["policies"].items()
    ]
    valid = [policy for policy in policies if policy.get("execution_pass")]
    numeric = [policy for policy in policies if policy.get("numeric_reference_pass")]
    result = {
        "schema": "p2-v3-private-evaluation-v1",
        "candidate_dir": str(candidate),
        "policies": policies,
        "policies_execution_pass": len(valid),
        "policies_numeric_reference_pass": len(numeric),
        "all_execution_pass": len(valid) == 5,
        "all_numeric_reference_pass": len(numeric) == 5,
        "note": "Semantic validity remains a separate blinded review.",
    }
    output = Path(args.output)
    if not output.is_absolute():
        output = candidate / output
    output.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
