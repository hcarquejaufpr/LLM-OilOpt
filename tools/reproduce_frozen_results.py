#!/usr/bin/env python3
"""Read-only arithmetic audit of archived results. No candidate imports,
simulator, optimizer, model fitting, network or experimental sessions.
"""
from pathlib import Path
from collections import Counter, defaultdict
from math import comb, isclose
import argparse, csv, gzip, json

ROOT=Path(__file__).resolve().parents[1]
ARC=ROOT/'revised-paper/archive'
COMP=ARC/'05_Experimentos_LLM/P2_COMPLEMENTAR_MUNDI'
REP=ARC/'07_Artigo_Codex/REPLICACAO_N2_20261130/Replicacao_N2'
LOCAL=REP/'Avaliacao_N2_Local'
UNIFORM=COMP/'RECONCILIACAO_UNIFICADA/PLANO_FECHAMENTO_ARTIGO/BENCHMARK_UNIFORME_PROPOSTO'
def load(p): return json.loads(p.read_text())
def csvrows(p):
    with p.open(newline='') as f: return list(csv.DictReader(f))
def paired(pairs):
    n=len(pairs);both=sum(a and b for a,b in pairs)
    only_b=sum(not a and b for a,b in pairs);only_a=sum(a and not b for a,b in pairs)
    d=only_a+only_b
    p=min(1.,2*sum(comb(d,i) for i in range(min(only_a,only_b)+1))/2**d)
    return dict(pairs=n,A=sum(a for a,b in pairs),B=sum(b for a,b in pairs),
                both_success=both,only_B=only_b,only_A=only_a,p_exact_two_sided=p)
def audit():
    out={}
    legacy=csvrows(ROOT/'benchmark/p2-v3/ANALISE_M1_M4_P2_V3/M1_BLOCK_AUDIT.csv')
    old=paired([(r['A_M1']=='PASS',r['B_M1']=='PASS') for r in legacy])
    assert (old['pairs'],old['A'],old['B'],old['p_exact_two_sided'])==(8,7,8,1.)
    out['N0_original_M1']=old
    ab=COMP/'RECONCILIACAO_UNIFICADA/ABERTURA_CONTROLADA_HISTORICA_V1/RESULTADOS_AB_HISTORICO'
    rows=csvrows(ab/'PARES_AB.csv');results={}
    for level in ['N0','N1','N2']:
        results[level]=paired([(r['A_M1']=='True',r['B_M1']=='True') for r in rows if r['level']==level])
    out['historical_evaluator_applied_retrospectively']=results
    # Primary strict triage stays distinct from the retrospective evaluator.
    out['historical_strict_triage']=load(COMP/'AVALIACAO_M1/RESUMO_CEGO_20261129.json')
    out['historical_strict_triage'].pop('review_sheet_sha256',None)
    assert out['historical_strict_triage']['automatically_classified_FAIL']==5
    assert out['historical_strict_triage']['inconclusive']==59
    meta={r['run_id']:r for r in load(REP/'matriz.json')}
    mapping=load(LOCAL/'avaliacao/mapa_restrito.json')
    candidates=load(LOCAL/'avaliacao/resultados_candidatos.json')
    policy_results=load(LOCAL/'avaliacao/resultados_politicas.json')
    assert len(candidates)==79 and len(policy_results)==395
    frozen=load(LOCAL/'RESULTADO_AB.json');rep_results={}
    for criterion in ['primary','historical']:
        pairs=defaultdict(dict)
        for r in candidates:
            m=meta[mapping[r['candidate']]]
            pairs[m['pair']][m['condition']]=r[criterion]=='FIVE_POINTS_CONSISTENT'
        complete=[(v['A'],v['B']) for v in pairs.values() if set(v)=={'A','B'}]
        z=paired(complete);f=frozen[criterion]
        assert z['pairs']==39 and z['only_B']==f['somente_B_consistente'] and z['only_A']==f['somente_A_consistente']
        assert z['p_exact_two_sided']==f['mcnemar_p']
        rep_results[criterion]=z
    counts=dict(Counter(r['primary']['status'] for r in policy_results))
    assert counts=={'NO_VIOLATION_AT_REPORTED_POINT':380,'VIOLATION_AT_REPORTED_POINT':5,'INSUFFICIENT':10}
    out['N2_replication_primary_and_separate_historical_sensitivity']=rep_results
    out['N2_replication_policy_counts']=counts
    intervals=load(LOCAL/'sensibilidade/INTERVALOS.json')
    # These counts are explicitly fixed in the archived intervalos.py. The
    # diagnostic narrative is evidence, not a fresh reclassification here.
    s=paired([(True,True)]*37+[(False,True),(True,False)])
    assert intervals['sensibilidade']['mcnemar_p']==s['p_exact_two_sided']==1.
    out['N2_post_unblinding_sensitivity_published_counts']=s
    exploration=csvrows(ARC/'06_Resultados/auditoria_milp_pwl_20261021/cenarios_reconstruidos.csv')
    hist=[r for r in exploration if r['role']=='historico']
    complete=[r for r in hist if abs(float(r['T_final_days'])-3600)<1e-6]
    assert len(hist)==669 and len(complete)==666
    out['exploration']={'records':len(hist),'complete_3600':len(complete),'by_source':dict(Counter(r['source'] for r in hist))}
    cal=csvrows(ARC/'03_Modelo_Reduzido/P2_ARTIGO_20261022/P2_CAMADA1_DATASET.csv')
    deficit=sum(float(r[f'INJECT{i}_req'])-float(r[f'INJECT{i}_real'])>1e-4 for r in cal for i in range(1,9))
    assert len(cal)==51 and deficit==150
    out['final_calibration']={'scenarios':51,'well_scenario_pairs':408,'mean_deficit_gt_1e4':deficit,
        'requested_total_range':[min(float(r['Qtotal_req']) for r in cal),max(float(r['Qtotal_req']) for r in cal)],
        'hull_separation_min_q2_plus_q4':min(float(r['INJECT2_req'])+float(r['INJECT4_req']) for r in cal)}
    plan=load(UNIFORM/'PLANO_N0.json')
    ref=load(ROOT/'benchmark/p2-v3/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json')['policies']
    public=load(ROOT/'benchmark/p2-v3/shared/problema_p2_public.json')
    allocations=[]
    for r in plan['cases']:
        q=r['q'];target=sum(ref[r['policy']]['requested'])
        assert q['INJECT1']==79.5 and abs(sum(q.values())-target)<1e-8
        free=[]
        for w,(lo,hi) in public['decision_variables']['domains'].items():
            assert lo-1e-8<=q[w]<=hi+1e-8
            if lo+1e-8<q[w]<hi-1e-8:free.append(q[w])
        assert free
        c=free[0]
        assert all(abs(q[w]-min(hi,max(lo,c)))<1e-8 for w,(lo,hi) in public['decision_variables']['domains'].items())
        allocations.append({'policy':r['policy'],'requested_total':sum(q.values()),'common_unbounded_level':c,'KKT_identity_verified':True})
    out['minimum_dispersion_saved_vectors_KKT_check_without_optimization']=allocations
    physical=csvrows(UNIFORM/'CONSOLIDACAO_FINAL/TABELA_FISICA_COMPLETA.csv')
    gains=csvrows(UNIFORM/'CONSOLIDACAO_FINAL/GANHOS_OTIMIZACAO.csv')
    for r in gains:
        variants={v['distribution']:v for v in physical if v['policy']==r['policy']}
        u,o=variants['uniforme'],variants['otimizada']
        assert isclose(float(o['FOPT'])-float(u['FOPT']),float(r['oil_gain_sm3']),abs_tol=1e-8)
        assert isclose(float(u['FWIT'])-float(o['FWIT']),float(r['water_saved_sm3']),abs_tol=1e-8)
    out['operational_comparison_saved_gains']=gains
    frozen_physics=[]
    for p in sorted(LOCAL.glob('FISICA*/*/RESULTADO_OPM.json')):
        x=load(p)
        assert abs(x['horizon_days']-3600)<1e-6
        assert max(w['WBHP_max_barsa'] for w in x['wells'].values())<=420.001
        frozen_physics.append({'case':x['policy'],'FOPT':x['FOPT_OPM_sm3'],'FWIT':x['FWIT_OPM_sm3'],'FWIT_budget_ok':x['FWIT_budget_ok']})
    assert len(frozen_physics)==7 and sum(x['FWIT_budget_ok'] for x in frozen_physics)==4
    out['seven_complementary_OPM_runs']=frozen_physics
    model=load(ARC/'03_Modelo_Reduzido/P2_ARTIGO_20261022/P2_CAMADA2_MODELOS.json')['models']['FOPT']
    assert model['development_E3_e2e_RMSE']==211.50070023116936
    assert model['refit_oracle_metrics']['RMSE']==159.58192763911015
    out['FOPT_saved_metrics']={'development_E3_e2e_RMSE':model['development_E3_e2e_RMSE'],'refit_oracle_RMSE':model['refit_oracle_metrics']['RMSE']}
    temporal=ROOT/'revised-paper/temporal-cal51/series_temporais_cal51.csv.gz'
    with gzip.open(temporal,'rt') as f: reports=list(csv.DictReader(f))
    partial=[r for r in reports if 0<float(r['WWIR_sm3_day'])<float(r['requested_sm3_day'])-1e-4]
    assert len(reports)==48960 and len({r['case_id'] for r in reports})==51
    assert len(partial)==2708 and all(float(r['WBHP_barsa'])>=419.999 for r in partial)
    out['selected_temporal_calibration_association']={'reports':len(reports),'partial_reports':len(partial),'all_partial_pressure_ge419_999':True,'causal_claim':False}
    return out

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,help='Optional output JSON; never writes archived evidence')
    args=parser.parse_args();result=audit();text=json.dumps(result,ensure_ascii=False,indent=2)+'\n'
    if args.output:
        if args.output.resolve().is_relative_to(ARC.resolve()):raise SystemExit('Refusing to write archive')
        args.output.write_text(text)
    print(text)
