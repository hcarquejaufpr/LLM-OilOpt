#!/usr/bin/env python3
"""Análise determinística M1–M4 da campanha P2 v3 pós-unblinding.

Não altera artefatos originais. Reexecuta cada candidato em diretório temporário,
com a especificação pública v3 presente em shared/, para evitar o erro operacional
do evaluator pós-sessão que executou solve.py fora do layout esperado pelo candidato.
"""
from __future__ import annotations

import json
import math
import shutil
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

BASE = Path(__file__).resolve().parent
MAP = BASE / "MAPA_CANDIDATO_CONDICAO_PAR_P2_V3.json"
BLIND = BASE / "AVALIACAO_SEMANTICA_CEGA_P2_V3" / "CONSOLIDADO_AVALIACAO_SEMANTICA_CEGA_P2_V3.json"
PUBLIC = BASE / "shared" / "problema_p2_public.json"
REF = BASE / "evaluator_private" / "REFERENCIA_P2_PRIVADA_V3.json"
EVAL = BASE / "evaluator_private" / "AVALIAR_P2_V3.py"
RUNS = BASE / "runs"
OUTDIR = BASE / "ANALISE_M1_M4_P2_V3"
DELIVERABLES = ("formulacao.md", "solve.py", "model.json", "evidence.json")

def load(path: Path):
    return json.loads(path.read_text())

def mean(xs):
    return statistics.fmean(xs) if xs else None

def median(xs):
    return statistics.median(xs) if xs else None

def rmse(xs):
    return math.sqrt(statistics.fmean(x*x for x in xs)) if xs else None


def exact_mcnemar(a_only, b_only):
    n = a_only + b_only
    if n == 0:
        return {"discordant_pairs": 0, "two_sided_p": 1.0}
    k = min(a_only, b_only)
    p = 2.0 * sum(math.comb(n, i) for i in range(k + 1)) / (2 ** n)
    return {"discordant_pairs": n, "two_sided_p": min(1.0, p)}

def paired_sign_test(deltas):
    nz = [d for d in deltas if abs(d) > 1e-15]
    n = len(nz)
    if n == 0:
        return {"n_nonzero": 0, "two_sided_p": 1.0, "median_delta": 0.0}
    pos = sum(d > 0 for d in nz)
    neg = n - pos
    k = min(pos, neg)
    p = 2.0 * sum(math.comb(n, i) for i in range(k + 1)) / (2 ** n)
    return {"n_nonzero": n, "positive": pos, "negative": neg,
            "two_sided_p": min(1.0, p), "median_delta": median(nz)}

def candidate_to_run(item):
    return f"P2V3{item['pair_id']}-{item['condition']}"

def execute_candidate(run_id: str):
    source = RUNS / run_id
    if not source.is_dir():
        raise RuntimeError(f"run ausente: {run_id}")
    with tempfile.TemporaryDirectory(prefix=f"{run_id}-") as td:
        tmp = Path(td)
        for name in DELIVERABLES:
            shutil.copy2(source / name, tmp / name)
        (tmp / "shared").mkdir()
        shutil.copy2(PUBLIC, tmp / "shared" / "problema_p2_public.json")
        output = tmp / "private_eval.json"
        cp = subprocess.run(
            [sys.executable, str(EVAL), str(tmp), "--output", str(output)],
            cwd=BASE, capture_output=True, text=True, timeout=700
        )
        if cp.returncode != 0 or not output.is_file():
            return {
                "operational_evaluator_pass": False,
                "evaluator_exit_code": cp.returncode,
                "evaluator_stderr_tail": cp.stderr[-1500:],
            }
        data = load(output)

        # Reexecute solve.py to capture q/r vectors for decision-error metrics.
        ref = load(REF)["policies"]
        per_policy = {}
        for pol, rpol in ref.items():
            sol = tmp / f"solution_{pol}.json"
            cp2 = subprocess.run(
                [sys.executable, str(tmp / "solve.py"), "--epsilon", str(rpol["epsilon_FWIT"]), "--output", str(sol)],
                cwd=tmp, capture_output=True, text=True, timeout=150
            )
            if cp2.returncode != 0 or not sol.is_file():
                per_policy[pol] = {"execution_pass": False, "exit_code": cp2.returncode}
                continue
            s = load(sol)
            wells = load(PUBLIC)["wells"]
            qref = rpol["requested"]
            rref = rpol["realized"]
            qerr = max(abs(float(s["requested"][w]) - float(qref[i])) for i, w in enumerate(wells))
            rerr = max(abs(float(s["realized"][w]) - float(rref[i])) for i, w in enumerate(wells))
            per_policy[pol] = {
                "execution_pass": True,
                "q_max_abs_error_vs_reference": qerr,
                "r_max_abs_error_vs_reference": rerr,
                "candidate_FOPT": float(s["FOPT"]),
                "candidate_FWIT": float(s["FWIT"]),
                "reference_FOPT": float(rpol["FOPT"]),
                "reference_FWIT": float(rpol["FWIT"]),
                "FOPT_abs_error_vs_reference": abs(float(s["FOPT"])-float(rpol["FOPT"])),
                "FWIT_abs_error_vs_reference": abs(float(s["FWIT"])-float(rpol["FWIT"])),
            }
        return {
            "operational_evaluator_pass": True,
            "private_evaluation": data,
            "per_policy": per_policy,
        }

def auditability(candidate_id: str):
    ficha = BASE / "AVALIACAO_SEMANTICA_CEGA_P2_V3" / candidate_id / "ficha.json"
    if not ficha.is_file():
        return []
    return load(ficha).get("auditability_observations", [])

def summarize_candidate(candidate_id, mapping, semantic_pass, execdata):
    run_id = candidate_to_run(mapping)
    result = {
        "candidate_id": candidate_id,
        "pair_id": mapping["pair_id"],
        "condition": mapping["condition"],
        "run_id": run_id,
        "M1_semantic_pass": semantic_pass,
        "auditability_observations": auditability(candidate_id),
    }
    if not execdata.get("operational_evaluator_pass"):
        result.update({
            "M2_policies_execution_pass": 0,
            "M2_all_execution_pass": False,
            "M3_available": False,
            "M4_ranking_pass": False,
            "M4_tradeoff_pass": False,
            "operational_error": execdata,
        })
        return result

    pe = execdata["private_evaluation"]
    result["M2_policies_execution_pass"] = pe["policies_execution_pass"]
    result["M2_all_execution_pass"] = pe["all_execution_pass"]
    result["M2_policies_numeric_reference_pass"] = pe["policies_numeric_reference_pass"]
    result["M2_all_numeric_reference_pass"] = pe["all_numeric_reference_pass"]

    pp = execdata["per_policy"]
    good = [pp[p] for p in ("P1","P2","P3","P4","P5") if pp.get(p,{}).get("execution_pass")]
    result["M3_available"] = len(good) == 5
    if len(good) == 5:
        ferrors=[x["FOPT_abs_error_vs_reference"] for x in good]
        werrors=[x["FWIT_abs_error_vs_reference"] for x in good]
        qerrors=[x["q_max_abs_error_vs_reference"] for x in good]
        rerrors=[x["r_max_abs_error_vs_reference"] for x in good]
        result.update({
            "M3_FOPT_MAE": mean(ferrors),
            "M3_FOPT_RMSE": rmse(ferrors),
            "M3_FOPT_MAX": max(ferrors),
            "M3_FWIT_MAE": mean(werrors),
            "M3_FWIT_RMSE": rmse(werrors),
            "M3_FWIT_MAX": max(werrors),
            "M3_q_max_abs_error": max(qerrors),
            "M3_r_max_abs_error": max(rerrors),
        })
        f=[pp[p]["candidate_FOPT"] for p in ("P1","P2","P3","P4","P5")]
        w=[pp[p]["candidate_FWIT"] for p in ("P1","P2","P3","P4","P5")]
        result["M4_ranking_pass"] = all(f[i] < f[i+1] + 1e-9 for i in range(4))
        result["M4_tradeoff_pass"] = (f[4] >= f[3] - 1e-9 and w[4] >= w[3] - 1e-9)
    else:
        result["M4_ranking_pass"] = False
        result["M4_tradeoff_pass"] = False
    return result

def condition_summary(rows, cond):
    rr=[r for r in rows if r["condition"]==cond]
    numeric=[r for r in rr if r.get("M3_available")]
    return {
        "n": len(rr),
        "M1_semantic_pass": sum(r["M1_semantic_pass"] for r in rr),
        "M2_all_execution_pass": sum(r["M2_all_execution_pass"] for r in rr),
        "M2_mean_policies_execution_pass": mean([r["M2_policies_execution_pass"] for r in rr]),
        "M2_all_numeric_reference_pass": sum(r.get("M2_all_numeric_reference_pass",False) for r in rr),
        "M3_n": len(numeric),
        "M3_median_FOPT_MAE": median([r["M3_FOPT_MAE"] for r in numeric]),
        "M3_median_FOPT_RMSE": median([r["M3_FOPT_RMSE"] for r in numeric]),
        "M3_median_FWIT_MAE": median([r["M3_FWIT_MAE"] for r in numeric]),
        "M3_median_q_max_abs_error": median([r["M3_q_max_abs_error"] for r in numeric]),
        "M3_median_r_max_abs_error": median([r["M3_r_max_abs_error"] for r in numeric]),
        "M4_ranking_pass": sum(r["M4_ranking_pass"] for r in rr),
        "M4_tradeoff_pass": sum(r["M4_tradeoff_pass"] for r in rr),
    }

def pair_summary(rows):
    by={(r["pair_id"],r["condition"]):r for r in rows}
    pairs=[]
    for pid in sorted({r["pair_id"] for r in rows}):
        a,b=by[(pid,"A")],by[(pid,"B")]
        rec={"pair_id":pid,
             "A_candidate":a["candidate_id"],"B_candidate":b["candidate_id"],
             "A_M1":a["M1_semantic_pass"],"B_M1":b["M1_semantic_pass"],
             "A_M2":a["M2_policies_execution_pass"],"B_M2":b["M2_policies_execution_pass"],
             "A_M4_ranking":a["M4_ranking_pass"],"B_M4_ranking":b["M4_ranking_pass"],
             "A_M4_tradeoff":a["M4_tradeoff_pass"],"B_M4_tradeoff":b["M4_tradeoff_pass"]}
        if a.get("M3_available") and b.get("M3_available"):
            rec.update({
                "delta_B_minus_A_FOPT_MAE": b["M3_FOPT_MAE"]-a["M3_FOPT_MAE"],
                "delta_B_minus_A_FWIT_MAE": b["M3_FWIT_MAE"]-a["M3_FWIT_MAE"],
                "delta_B_minus_A_q_max": b["M3_q_max_abs_error"]-a["M3_q_max_abs_error"],
                "delta_B_minus_A_r_max": b["M3_r_max_abs_error"]-a["M3_r_max_abs_error"],
            })
        pairs.append(rec)
    return pairs

def main():
    mapping_data=load(MAP)
    blind=load(BLIND)
    semantic_pass=set(blind["pass_candidate_ids"])
    mapping={x["candidate_id"]:x for x in mapping_data["mapping"]}
    if set(mapping) != semantic_pass | {x["candidate_id"] for x in blind["failures"]}:
        raise SystemExit("mapa e avaliação cega não cobrem o mesmo conjunto de 16 candidatos")

    rows=[]
    for cid in sorted(mapping):
        run_id=candidate_to_run(mapping[cid])
        data=execute_candidate(run_id)
        rows.append(summarize_candidate(cid,mapping[cid],cid in semantic_pass,data))
        print(f"{cid} {run_id}: M1={'PASS' if cid in semantic_pass else 'FAIL'} M2={rows[-1]['M2_policies_execution_pass']}/5")

    pairs = pair_summary(rows)
    m1_a_only = sum(p["A_M1"] and not p["B_M1"] for p in pairs)
    m1_b_only = sum(p["B_M1"] and not p["A_M1"] for p in pairs)
    m2_a_only = sum((p["A_M2"] == 5) and (p["B_M2"] != 5) for p in pairs)
    m2_b_only = sum((p["B_M2"] == 5) and (p["A_M2"] != 5) for p in pairs)
    paired_numeric = [p for p in pairs if "delta_B_minus_A_FOPT_MAE" in p]
    result={
        "schema":"p2-v3-m1-m4-analysis-v2",
        "methodological_note":"Post-unblinding deterministic analysis. Original blind semantic evaluation is reused unchanged. Candidate execution is repeated in a temporary layout that includes shared/problema_p2_public.json; original runs are not modified.",
        "candidate_count":len(rows),
        "conditions":{"A":condition_summary(rows,"A"),"B":condition_summary(rows,"B")},
        "pairs":pairs,
        "paired_inference":{
            "M1_exact_mcnemar": exact_mcnemar(m1_a_only, m1_b_only),
            "M2_exact_mcnemar": exact_mcnemar(m2_a_only, m2_b_only),
            "M3_FOPT_MAE_sign_test": paired_sign_test([p["delta_B_minus_A_FOPT_MAE"] for p in paired_numeric]),
            "M3_FWIT_MAE_sign_test": paired_sign_test([p["delta_B_minus_A_FWIT_MAE"] for p in paired_numeric]),
            "M3_q_max_sign_test": paired_sign_test([p["delta_B_minus_A_q_max"] for p in paired_numeric]),
            "M3_r_max_sign_test": paired_sign_test([p["delta_B_minus_A_r_max"] for p in paired_numeric]),
            "interpretation_guardrail":"n=8 pairs; inferential results are exploratory. Report effect sizes and paired discordances, not superiority claims."
        },
        "candidates":rows,
        "fisher_called":False,
        "opm_called":False,
    }
    OUTDIR.mkdir(exist_ok=True)
    (OUTDIR/"RESULTADOS_M1_M4_P2_V3.json").write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n")

    md=["# P2 v3 — análise M1–M4","",
        "Análise pós-unblinding determinística. A avaliação semântica cega foi reutilizada sem alterações.","",
        "| Métrica | A | B |","|---|---:|---:|"]
    A,B=result["conditions"]["A"],result["conditions"]["B"]
    metrics=[
        ("M1 semantic PASS",A["M1_semantic_pass"],B["M1_semantic_pass"]),
        ("M2 candidatos 5/5 execução",A["M2_all_execution_pass"],B["M2_all_execution_pass"]),
        ("M2 média políticas executadas",A["M2_mean_policies_execution_pass"],B["M2_mean_policies_execution_pass"]),
        ("M2 candidatos 5/5 ref. numérica",A["M2_all_numeric_reference_pass"],B["M2_all_numeric_reference_pass"]),
        ("M3 mediana MAE FOPT",A["M3_median_FOPT_MAE"],B["M3_median_FOPT_MAE"]),
        ("M3 mediana MAE FWIT",A["M3_median_FWIT_MAE"],B["M3_median_FWIT_MAE"]),
        ("M3 mediana max |erro q|",A["M3_median_q_max_abs_error"],B["M3_median_q_max_abs_error"]),
        ("M3 mediana max |erro r|",A["M3_median_r_max_abs_error"],B["M3_median_r_max_abs_error"]),
        ("M4 ranking PASS",A["M4_ranking_pass"],B["M4_ranking_pass"]),
        ("M4 trade-off PASS",A["M4_tradeoff_pass"],B["M4_tradeoff_pass"]),
    ]
    for name,a,b in metrics:
        md.append(f"| {name} | {a} | {b} |")
    md += ["","## Pareamento","",
           "| Par | A | B | M1 A/B | M2 A/B | Δ(B−A) MAE FOPT | Δ(B−A) MAE FWIT |",
           "|---|---|---|---|---:|---:|---:|"]
    for p in result["pairs"]:
        md.append(f"| {p['pair_id']} | {p['A_candidate']} | {p['B_candidate']} | {p['A_M1']}/{p['B_M1']} | {p['A_M2']}/{p['B_M2']} | {p.get('delta_B_minus_A_FOPT_MAE','NA')} | {p.get('delta_B_minus_A_FWIT_MAE','NA')} |")
    inf = result["paired_inference"]
    md += ["", "## Inferência pareada exploratória", "",
           f"- M1 McNemar exato: p={inf['M1_exact_mcnemar']['two_sided_p']}",
           f"- M2 McNemar exato: p={inf['M2_exact_mcnemar']['two_sided_p']}",
           f"- M3 FOPT MAE sign test: p={inf['M3_FOPT_MAE_sign_test']['two_sided_p']}",
           f"- M3 FWIT MAE sign test: p={inf['M3_FWIT_MAE_sign_test']['two_sided_p']}",
           "", "**Guardrail:** n=8 pares; interpretar como evidência exploratória, não como prova de superioridade."]
    (OUTDIR/"RELATORIO_M1_M4_P2_V3.md").write_text("\n".join(md)+"\n")
    print(json.dumps({"conditions": result["conditions"], "paired_inference": result["paired_inference"]},indent=2,ensure_ascii=False))

if __name__=="__main__":
    main()
