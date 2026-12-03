from pathlib import Path
import json,csv,hashlib,re,math,datetime
from opm.io.ecl import ESmry
REPO=Path('${PROJECT_ROOT}')
U=REPO/'05_Experimentos_LLM/P2_COMPLEMENTAR_MUNDI/RECONCILIACAO_UNIFICADA/PLANO_FECHAMENTO_ARTIGO/BENCHMARK_UNIFORME_PROPOSTO'
O=U/'CONSOLIDACAO_FINAL';O.mkdir(exist_ok=True)
OLD=REPO/'03_Modelo_Reduzido/P2_ARTIGO_20261022/VALIDACAO_FISICA_POS_OTIMIZACAO_P2_V3_20261025'
def load(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checks=[];source={};rows=[];gains=[];wellrows=[];warns={};timings=[]
def check(name,value):
 checks.append({'check':name,'passed':bool(value)})
 if not value:print('CHECK ALERT',name)
def hashcheck(path,h):
 source[str(path)]=sha(path);check('hash '+str(path),source[str(path)]==h)
plan=load(U/'PLANO_N0.json');pub=load(REPO/'05_Experimentos_LLM/P2_V3_20261023/shared/problema_p2_public.json');ref=load(REPO/plan['reference'])
for p,h in load(U/'FONTES_SHA256.json').items():hashcheck(Path(p),h)
for p,h in load(U/'MANIFESTO_LIBERACAO.json').items():hashcheck(U/p,h)
hashcheck(REPO/plan['reference'],plan['reference_sha256'])
check('authorization pins approved N0 plan',load(U/'AUTORIZACAO.json')['plan_sha256']==sha(U/'PLANO_N0.json'))
for c in plan['cases']:
 p=c['policy'];physical=[]
 for variant in ['uniforme','otimizada']:
  if variant=='uniforme' and p!='P5':
   run=U/'execucoes/N0'/p;rec=load(run/'checkpoint.json');z=load(run/'resultado.json')['physical'];case=run/'caso';q=c['q']
   check(p+' checkpoint finished',rec['state']=='finished');check(p+' checkpoint matches plan',rec['plan_sha256']==sha(U/'PLANO_N0.json'));timings.append(rec['wall_seconds'])
   for n,h in load(run/'staging.json')['inputs_sha256'].items():hashcheck(case/n,h)
   for n,h in load(run/'resultado.json')['outputs_sha256'].items():hashcheck(case/n,h)
   log=(run/'flow.stdout').read_text();check(p+' numerical run reached summary','Simulation time:' in log and 'Wasted:' in log)
   check(p+' stderr empty',not (run/'flow.stderr').read_text().strip());check(p+' MPI/OMP one','Number of MPI processes:         1' in log and 'Threads per MPI process:         1' in log)
   warns[p]=sorted(set(re.sub(r'\x1b\[[0-9;]*m','',s.strip()) for s in log.splitlines() if 'Warning:' in s))
   source[str(run/'resultado.json')]=sha(run/'resultado.json')
  elif variant=='uniforme':
   case=Path(c['reuse_source']);q=c['q'];z=None
   check('P5 reused',load(U/'execucoes/N0/P5/checkpoint.json')['state']=='reused')
  else:
   run=OLD/'execucoes'/p;rec=load(run/'EXECUTION_RECEIPT.json');case=REPO/rec['cwd'];q={f'INJECT{i+1}':v for i,v in enumerate(ref['policies'][p]['q'])};z=load(run/'RESULTADO_OPM.json')
   check(p+' optimized exit zero',rec['exit_code']==0)
   for n,h in load(run/'OUTPUT_MANIFEST.json').items():hashcheck(case/n,h['sha256'])
   source[str(run/'RESULTADO_OPM.json')]=sha(run/'RESULTADO_OPM.json')
  s=ESmry(str(case/'EGG_MODEL_ECL.SMSPEC'));t=[float(v) for v in s['TIME']];f=float(s['FOPT'][-1]);w=float(s['FWIT'][-1]);dt=[t[0]]+[b-a for a,b in zip(t,t[1:])]
  check(p+' '+variant+' 3600 days and 120 report steps',t[-1]==3600 and len(t)==120 and all(v>0 for v in dt))
  check(p+' '+variant+' cumulative monotone',all(b>=a for key in ['FOPT','FWIT'] for a,b in zip(s[key],s[key][1:])))
  if z:
   check(p+' '+variant+' raw FOPT/FWIT match JSON',f==z['FOPT_OPM_sm3'] and w==z['FWIT_OPM_sm3'])
  else:
   inv=next(x for x in load(U/'INVENTARIO_UNIFORMES.json')['uniform_rows'] if x['case_id']=='egg-baseline');check('P5 raw matches reused inventory',f==float(inv['FOPT_final']) and w==float(inv['FWIT_final']))
  schedule=(case/'SCHEDULE_NEW.INC').read_text();parsed={a:float(b) for a,b in re.findall(r"'(INJECT\d)'\s+'WATER'\s+'OPEN'\s+'RATE'\s+([\d.eE+-]+)",schedule)}
  check(p+' '+variant+' requested rates match actual schedule',len(parsed)==8 and all(math.isclose(parsed[k],v,abs_tol=1e-8) for k,v in q.items()))
  check(p+' '+variant+' q inside original domains',q['INJECT1']==79.5 and all(l-1e-9<=q[k]<=h+1e-9 for k,(l,h) in pub['decision_variables']['domains'].items()))
  means=[];pressures=[]
  for k in q:
   rate=[float(v) for v in s['WWIR:'+k]];pressure=[float(v) for v in s['WBHP:'+k]];mean=sum(a*b for a,b in zip(dt,rate))/t[-1];means.append(mean);pressures.append(max(pressure))
   check(p+' '+variant+' '+k+' pressure<=420 and actual<=requested',max(pressure)<=420+1e-3 and min(rate)>=0 and max(rate)<=q[k]+1e-4)
   wellrows.append({'policy':p,'distribution':variant,'injector':k,'q_requested':q[k],'WWIR_mean_report_weighted':mean,'WWIR_final':rate[-1],'WBHP_max':max(pressure)})
  row={'policy':p,'distribution':variant,'Q_requested':sum(q.values()),'Q_realized_FWIT_over_T':w/t[-1],'Q_realized_WWIR_mean':sum(means),'FOPT':f,'FWIT':w,'WBHP_max':max(pressures),'horizon':t[-1],'epsilon':c['model_requested_vs_realized_screen']['epsilon'],'FWIT_minus_epsilon':w-c['model_requested_vs_realized_screen']['epsilon'],'source':str(case)};rows.append(row);physical.append(row)
 a,b=physical;df=b['FOPT']-a['FOPT'];saving=a['FWIT']-b['FWIT']
 gains.append({'policy':p,'oil_gain_sm3':df,'oil_gain_percent':100*df/a['FOPT'],'water_saved_sm3':saving,'water_saved_percent':100*saving/a['FWIT'],'delta_requested_total':b['Q_requested']-a['Q_requested'],'delta_realized_FWIT_over_T':b['Q_realized_FWIT_over_T']-a['Q_realized_FWIT_over_T'],'oil_gain_not_from_more_total_water':df>0 and saving>=0})
check('all raw physical values agree with existing consolidation',all(float(next(x for x in csv.DictReader((U/'COMPARACAO_FISICA_N0_N1.csv').open()) if x['policy']==g['policy'])['delta_FOPT_optimized_minus_comparator'])==g['oil_gain_sm3'] for g in gains))
def writecsv(name,data):
 with (O/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
writecsv('TABELA_FISICA_COMPLETA.csv',rows);writecsv('GANHOS_OTIMIZACAO.csv',gains);writecsv('VAZOES_POR_INJETOR.csv',wellrows)
receipt={'time':datetime.datetime.now().astimezone().isoformat(),'status':'PASS' if all(c['passed'] for c in checks) else 'ALERT','checks':checks,'hash_checks':sum(c['check'].startswith('hash ') for c in checks),'new_case_wall_seconds':timings,'warnings_new_cases':warns,'no_Flow_or_solver_invoked':True,'no_A_B_map_read':True,'sources_sha256':source,'raw_summary_read_only':True}
(O/'INTEGRIDADE_E_VALIDACAO.json').write_text(json.dumps(receipt,indent=2)+'\n')
(O/'RESULTADOS.json').write_text(json.dumps({'physical':rows,'gains':gains},indent=2)+'\n')
print(json.dumps({'status':receipt['status'],'checks':len(checks),'hashes':receipt['hash_checks'],'duration_new_cases_seconds':sum(timings),'gains':gains},indent=2))
