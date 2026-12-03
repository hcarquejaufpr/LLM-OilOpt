#!/usr/bin/env python3
"""Only consolidate retained JSON; never invokes Flow, solver or LLM."""
import csv, hashlib, json
from pathlib import Path
D=Path(__file__).resolve().parent
REPO=D.parents[4]
BASE=REPO/'03_Modelo_Reduzido/P2_ARTIGO_20261022/VALIDACAO_FISICA_POS_OTIMIZACAO_P2_V3_20261025/execucoes'
def load(p):return json.loads(p.read_text())
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
plan=load(D/'PLANO_N0.json');rows=[];sources={str(D/'PLANO_N0.json'):digest(D/'PLANO_N0.json')}
for c in plan['cases']:
 p=c['policy'];ref=BASE/p/'RESULTADO_OPM.json';o=load(ref);sources[str(ref)]=digest(ref)
 row={'policy':p,'status':'PENDING','Q_requested_optimized':c['optimized_requested_total'],'Q_requested_comparator':sum(c['q'].values()),'FOPT_optimized':o['FOPT_OPM_sm3'],'FWIT_optimized':o['FWIT_OPM_sm3'],'R_FWIT_T_optimized':o['FWIT_OPM_sm3']/o['horizon_days'],'R_WWIR_mean_optimized':o['R_OPM_sum_well_time_weighted_mean_sm3_day']}
 if p=='P5':
  invpath=D/'INVENTARIO_UNIFORMES.json';inv=next(x for x in load(invpath)['uniform_rows'] if x['case_id']=='egg-baseline');sources[str(invpath)]=digest(invpath)
  f=float(inv['FOPT_final']);w=float(inv['FWIT_final']);r=float(inv['Qtotal_FWIT_over_T']);rw=None;pressure=float(inv['WBHP_max_all']);row['status']='REUSED_EXISTING';row['comparator_source']=str(invpath)
 else:
  cp=D/'execucoes'/'N0'/p/'checkpoint.json';out=cp.parent/'resultado.json'
  if not cp.exists() or load(cp).get('state')!='finished' or not out.exists():
   rows.append(row);continue
  x=load(out);z=x['physical'];f=z['FOPT_OPM_sm3'];w=z['FWIT_OPM_sm3'];r=w/z['horizon_days'];rw=z['R_OPM_sum_well_time_weighted_mean_sm3_day'];pressure=max(v['WBHP_max_barsa'] for v in z['wells'].values());row['status']='FINISHED';row['comparator_source']=str(out);sources[str(out)]=digest(out)
  if abs(z['horizon_days']-o['horizon_days'])>1e-6:raise SystemExit('Horizons differ: '+p)
  for k,h in x['outputs_sha256'].items():
   if digest(out.parent/'caso'/k)!=h:raise SystemExit('Output changed: '+p+'/'+k)
  if not all(x['checks'].values()):row['status']='FINISHED_WITH_CHECK_ALERT'
 df=o['FOPT_OPM_sm3']-f;dw=o['FWIT_OPM_sm3']-w
 row.update(FOPT_comparator=f,FWIT_comparator=w,R_FWIT_T_comparator=r,R_WWIR_mean_comparator=rw,WBHP_max_comparator=pressure,delta_FOPT_optimized_minus_comparator=df,delta_FWIT_optimized_minus_comparator=dw,FOPT_per_FWIT_optimized=o['FOPT_OPM_sm3']/o['FWIT_OPM_sm3'],FOPT_per_FWIT_comparator=f/w,epsilon=c['model_requested_vs_realized_screen']['epsilon'],FWIT_excess_optimized=o['FWIT_OPM_sm3']-c['model_requested_vs_realized_screen']['epsilon'],FWIT_excess_comparator=w-c['model_requested_vs_realized_screen']['epsilon'])
 row['interpretation']='More oil with more realized water: allocation effect not isolated' if df>0 and dw>0 else ('Observed more oil with no more realized water; not proof of isolated causality or global optimality' if df>0 and dw<=0 else 'Report oil and water differences jointly; no optimized-allocation gain established')
 rows.append(row)
cols=list(dict.fromkeys(k for r in rows for k in r))
with (D/'COMPARACAO_FISICA_N0_N1.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(rows)
(D/'COMPARACAO_FISICA_N0_N1.json').write_text(json.dumps({'scope':'Post-hoc same requested total; realized water not matched','complete':all(x['status']!='PENDING' for x in rows),'rows':rows,'sources_sha256':sources},indent=2)+'\n')
print('Consolidated retained results:', ', '.join(x['policy']+'='+x['status'] for x in rows))
