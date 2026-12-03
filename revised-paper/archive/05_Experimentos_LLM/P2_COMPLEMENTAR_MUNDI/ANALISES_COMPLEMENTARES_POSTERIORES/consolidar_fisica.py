import sys,csv,json,math
from pathlib import Path
B=Path(__file__).resolve().parent.parent;sys.path.insert(0,str(B));from campanha import read,write
D=Path(__file__).resolve().parent;source=B/'validacao_fisica_n2/resultados.json'
if not source.exists():raise SystemExit('OPM ainda não encerrou as três simulações')
results=read(source);refs=read(B/'N2/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json')['policies'];rows=[]
for policy in ['P1','P2','P3','P4','P5']:
 a=results[policy];z=a['physical'];r=refs[policy]
 rows.append({'policy':policy,'execution':a['state'],'FOPT_model':r['FOPT'],'FOPT_OPM':z['FOPT_OPM_sm3'],'FOPT_error_OPM_minus_model':z['FOPT_OPM_sm3']-r['FOPT'],'FWIT_model':r['FWIT'],'FWIT_OPM':z['FWIT_OPM_sm3'],'FWIT_error_OPM_minus_model':z['FWIT_OPM_sm3']-r['FWIT'],'epsilon_FWIT':r['epsilon_FWIT'],'physical_FWIT_above_epsilon':z['FWIT_OPM_sm3']>r['epsilon_FWIT']+1,'WBHP_max_barsa':max(w['WBHP_max_barsa'] for w in z['wells'].values()),'horizon_days':z['horizon_days'],'checks_pass':all(a['checks'].values())})
with (D/'VALIDACAO_FISICA_N2.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
summary={'new_simulations':sum(r['execution']=='finished' for r in rows),'reused':sum(r['execution']=='reused' for r in rows),'all_checks_pass':all(r['checks_pass'] for r in rows),'horizon_days':3600,'n_policies':5,'FOPT_MAE_all5':sum(abs(r['FOPT_error_OPM_minus_model']) for r in rows)/5,'FWIT_MAE_all5':sum(abs(r['FWIT_error_OPM_minus_model']) for r in rows)/5,'FOPT_ranking_preserved':all(rows[i]['FOPT_OPM']<rows[i+1]['FOPT_OPM'] for i in range(4)),'FWIT_above_model_epsilon_count':sum(r['physical_FWIT_above_epsilon'] for r in rows),'interpretation':'Independent physical fidelity check, not a change to M1–M4, not physical global optimality and not physical gain. Epsilon violations in OPM are external discrepancies, not grounds to rewrite the MILP or classifications.'}
write(D/'RESUMO_FISICO_N2.json',summary);print(json.dumps(summary,indent=2))
