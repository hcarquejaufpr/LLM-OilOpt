#!/usr/bin/env python3
"""Terminal controller. Never retries a started experimental session."""
import argparse,fcntl,hashlib,json,os,shutil,subprocess,tempfile,time
from pathlib import Path
B=Path(__file__).resolve().parent
IMAGE='sha256:64905896cff906a60962623f76421519fbbffcfc75f940558170a5765f3a7837'
def read(p):return json.loads(p.read_text())
def write(p,x):
 p.parent.mkdir(parents=True,exist_ok=True);t=p.with_suffix('.tmp');t.write_text(json.dumps(x,indent=2)+'\n');t.replace(p)
def log(s):
 line=time.strftime('%Y-%m-%d %H:%M:%S ')+s;print(line,flush=True)
 with (B/'campanha.log').open('a') as f:f.write(line+'\n')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def gate():
 p=B/'gate.json'
 if not p.exists() or not read(p).get('ready') or not read(p).get('henrique_approval_received_after_review'):raise SystemExit('BLOCKED: gate.json não aprova a campanha; consulte ESTADO_PREPARACAO.md')
 if sha(B/'freeze.json')!=read(p)['freeze_sha256']:raise SystemExit('Manifesto de congelamento alterado')
 auth=read(B/'AUTORIZACAO_COMPLEMENTAR.json')
 if not auth.get('authorized') or auth.get('sessions')!=64:raise SystemExit('Escopo de autorização inválido')
 rows=read(B/'matriz.json')
 if len(rows)!=64 or len({r['run_id'] for r in rows})!=64:raise SystemExit('Matriz inválida')
 for level in ['N1','N2']:
  sequences=[''.join(r['condition'] for r in rows if r['level']==level and r['pair']==i) for i in range(1,17)]
  if sequences.count('AB')!=8 or sequences.count('BA')!=8:raise SystemExit('Balanceamento inválido')
 for name,digest in read(B/'freeze.json').items():
  if sha(B/name)!=digest:raise SystemExit('BLOCKED: hash divergente '+name)
def progress():
 states={}
 for row in read(B/'matriz.json'):
  p=B/'runs'/row['run_id']/'checkpoint.json';s=read(p)['state'] if p.exists() else 'pending';states[s]=states.get(s,0)+1
 if (B/'pendencias_m1.json').exists():states['M1_pending']=len(read(B/'pendencias_m1.json')['pending_candidate_ids'])
 print(json.dumps(states,indent=2))
def execute():
 import signal
 signal.signal(signal.SIGTERM,lambda *_: (_ for _ in ()).throw(KeyboardInterrupt()))
 gate()
 lock=(B/'executor.lock').open('w');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 if shutil.disk_usage(B).free<1024**3:raise SystemExit('Menos de 1 GiB livre; nenhuma nova sessão iniciada')
 if not (Path.home()/'.codex/auth.json').is_file():raise SystemExit('Credencial ausente')
 for row in read(B/'matriz.json'):
  root=B/'runs'/row['run_id']; cp=root/'checkpoint.json'
  if cp.exists():
   state=read(cp)['state']
   if state=='running':raise SystemExit('Sessão interrompida: '+row['run_id']+'. Registrar incidente; não repetir automaticamente.')
   continue
  root.mkdir(parents=True);work=root/'work';work.mkdir()
  src=B/row['level']
  files=['shared/problema_p2_public.json','CONTRATO_ENTREGA.md']
  prompt='PROMPT_CONDICAO_A.md' if row['condition']=='A' else 'SDD_CONDICAO_B.md'
  files.append(prompt)
  if row['condition']=='B':files.append('B/public_tdd.py')
  for name in files:
   target=work/name;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(src/name,target)
  write(cp,{'state':'running','started':time.time(),'inputs':{f:sha(work/f) for f in files}})
  log('START '+row['run_id']);name='p2cmp-'+row['run_id'].lower()
  with tempfile.TemporaryDirectory(prefix='p2_auth_') as temp:
   auth=Path(temp);shutil.copyfile(Path.home()/'.codex/auth.json',auth/'auth.json');os.chmod(auth/'auth.json',0o600)
   cmd=['docker','run','--rm','--name',name,'-i','--read-only','--cap-drop','ALL','--security-opt','no-new-privileges','--pids-limit','128','--cpus','1','--memory','2g','--user',str(os.getuid())+':'+str(os.getgid()),'--tmpfs','/tmp:rw,nosuid,size=128m','--tmpfs','/home/pilot:rw,nosuid,size=32m','--mount',f'type=bind,src={work},dst=/work','--mount',f'type=bind,src={auth},dst=/auth','--mount','type=bind,src=/usr/local/lib/node_modules/@openai/codex,dst=/opt/codex,readonly','--env','CODEX_HOME=/auth','--env','HOME=/home/pilot','--workdir','/work','--entrypoint','/usr/local/bin/node',IMAGE,'/opt/codex/bin/codex.js','exec','--json','--ephemeral','--ignore-user-config','--ignore-rules','--skip-git-repo-check','-s','danger-full-access','-m','gpt-6-sol','-c','model_reasoning_effort=medium','-']
   start=time.monotonic()
   try:
    with (root/'events.jsonl').open('w') as out,(root/'stderr.log').open('w') as err:
     x=subprocess.run(cmd,input=(work/prompt).read_bytes(),stdout=out,stderr=err,timeout=1800);code=x.returncode
   except subprocess.TimeoutExpired:
    subprocess.run(['docker','kill',name],capture_output=True);code=124
   except BaseException:
    subprocess.run(['docker','kill',name],capture_output=True);raise
  changed=[f for f in files if not (work/f).is_file() or sha(work/f)!=read(cp)['inputs'][f]]
  service_error=False
  for line in (root/'events.jsonl').read_text(errors='replace').splitlines():
   try:
    event=json.loads(line)
    if event.get('type') in ['error','turn.failed']:service_error=True
   except ValueError:pass
  state='finished' if code==0 and not service_error else 'failed' 
  write(cp,dict(read(cp),state=state,exit_code=code,wall_seconds=time.monotonic()-start,changed_inputs=changed))
  log(state.upper()+' '+row['run_id'])
  # Infrastructure/auth/rate failures stop the campaign, no selective retries.
  if code not in [0,124] or changed or service_error:raise SystemExit('Incidente crítico; consulte logs. Sessão preservada.')
 log('Execução encerrada. Preparar pacote cego e revisar M1 antes de consolidar.')
def acknowledge(run_id,reason):
 if not reason:raise SystemExit('Motivo obrigatório')
 if run_id not in {r['run_id'] for r in read(B/'matriz.json')}:raise SystemExit('ID fora da matriz')
 lock=(B/'executor.lock').open('w');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 cp=B/'runs'/run_id/'checkpoint.json';old=read(cp)
 if old['state']!='running':raise SystemExit('Somente sessão interrompida ainda running')
 x=subprocess.run(['docker','inspect','--format','{{.State.Running}}','p2cmp-'+run_id.lower()],capture_output=True,text=True)
 if x.returncode==0 and x.stdout.strip()=='true':raise SystemExit('Contêiner ainda ativo')
 incident={'run_id':run_id,'reason':reason,'timestamp':time.time(),'checkpoint_before':old,'outcome':'interrupted; never retry'}
 write(B/'incidentes'/f'{run_id}.json',incident)
 write(cp,dict(old,state='interrupted',incident=reason));log('INTERRUPTED '+run_id+' '+reason)
def blind():
 rows=read(B/'matriz.json'); target=B/'pacote_cego'
 for row in rows:
  cp=B/'runs'/row['run_id']/'checkpoint.json'
  if not cp.exists() or read(cp)['state']=='running':raise SystemExit('Execução ainda não encerrada')
 if target.exists():raise SystemExit('Pacote existente; não sobrescrever')
 import secrets,random
 order=list(rows);random.Random(secrets.randbits(256)).shuffle(order);mapping={}
 target.mkdir()
 for i,row in enumerate(order,1):
  cid=f'C{i:03}';mapping[cid]=row;d=target/cid;d.mkdir()
  work=B/'runs'/row['run_id']/'work'
  from semantica import render,template
  d.rmdir()
  ledger=render(work,d)
  write(B/'mascaramento_privado'/f'{cid}.json',ledger)
  shutil.copyfile(B/row['level']/'shared/problema_p2_public.json',d/'problem.json')
  write(d/'ficha.json',template(cid))
 write(B/'mapa_privado.json',mapping)
 write(B/'compromisso_mapa.json',{'sha256':sha(B/'mapa_privado.json')})
 log('Pacote cego gerado. Mapas e logs não devem ser disponibilizados ao revisor. Inspecionar indícios de condição nos artefatos antes da revisão.')
def verify_map():
 if sha(B/'mapa_privado.json')!=read(B/'compromisso_mapa.json')['sha256']:raise SystemExit('Mapa alterado')
def freeze_m1():
 verify_map()
 mapping=read(B/'mapa_privado.json');fichas={}
 for cid in mapping:
  p=B/'pacote_cego'/cid/'ficha.json'
  from semantica import validate
  validate(read(p),mapping[cid]['level'])
  for name,h in read(B/'mascaramento_privado'/f'{cid}.json')['display'].items():
   if sha(B/'pacote_cego'/cid/name)!=h:raise SystemExit('Artefato mascarado alterado')
  fichas[cid]=sha(p)
 p=B/'congelamento_m1.json'
 if p.exists() and read(p)!=fichas:raise SystemExit('M1 alterada')
 write(p,fichas);log('M1 congelada')
def consolidate():
 verify_map()
 if not (B/'congelamento_m1.json').exists():raise SystemExit('Congele M1 primeiro')
 mapping=read(B/'mapa_privado.json'); fichas={}
 for cid in mapping:
  p=B/'pacote_cego'/cid/'ficha.json';f=read(p)
  if f['M1'] not in ['PASS','FAIL']:raise SystemExit('M1 pendente: '+cid)
  fichas[cid]=sha(p)
 freeze=B/'congelamento_m1.json'
 if freeze.exists():
  if read(freeze)!=fichas:raise SystemExit('M1 mudou após congelamento')
 else:write(freeze,fichas)
 from scipy.stats import binomtest,permutation_test
 import numpy as np
 result={};ds={}
 for level in ['N1','N2']:
  pairs={}
  for cid,r in mapping.items():
   if r['level']==level:pairs.setdefault(r['pair'],{})[r['condition']]=int(read(B/'pacote_cego'/cid/'ficha.json')['M1']=='PASS')
  if len(pairs)!=16 or any(set(p)!= {'A','B'} for p in pairs.values()):raise SystemExit('Pareamento incompleto')
  delta=[p['B']-p['A'] for p in pairs.values()];b=delta.count(1);c=delta.count(-1);ds[level]=np.array(delta)
  result[level]={'A':sum(p['A'] for p in pairs.values()),'B':sum(p['B'] for p in pairs.values()),'discordances_B':b,'discordances_A':c,'mcnemar_exact_two_sided':float(binomtest(b,b+c).pvalue) if b+c else 1.0}
 # Exploratory permutation of pair differences; exchangeability between levels is an explicit assumption.
 test=permutation_test((ds['N1'],ds['N2']),lambda a,b:np.mean(b)-np.mean(a),permutation_type='independent',n_resamples=99999,random_state=20261128)
 result['interaction_exploratory']={'difference_of_paired_risk_differences':float(test.statistic),'permutation_p':float(test.pvalue),'assumption':'Exchangeability of pair differences across N1/N2; not a causal complexity effect.'}
 for level in ['N1','N2']:
  summary={}
  for cond in ['A','B']:
   records=[]
   for cid,r in mapping.items():
    if r['level']==level and r['condition']==cond:
     f=B/'runs'/r['run_id']/'evaluation.json'
     if not f.exists():raise SystemExit('Avaliação numérica pendente: '+r['run_id'])
     records.append(read(f))
   valid=[x for x in records if x['all_execution_pass']]
   errors=[v['reference_FOPT_error'] for x in valid for v in x['policies']]
   ranking=[];tradeoff=[]
   for x in valid:
    pol=x['policies'];f=[v['candidate_FOPT'] for v in pol];w=[v['candidate_FWIT'] for v in pol]
    ranking.append(all(f[i]<f[i+1]+1e-9 for i in range(4)))
    tradeoff.append(f[4]>=f[3]-1e-9 and w[4]>=w[3]-1e-9)
   summary[cond]={'M2_all_five_execution':sum(x['all_execution_pass'] for x in records),'M3_mean_absolute_FOPT_error_complete_cases':float(np.mean(errors)) if errors else None,'M3_complete_cases':len(valid),'M4_FOPT_ranking':sum(ranking),'M4_tradeoff_pass':sum(tradeoff),'M4_evaluated':len(valid)}
   complete=[]
   for x in valid:
    z={}
    for metric,key in [('FOPT','reference_FOPT_error'),('FWIT','reference_FWIT_error')]:
     a=np.array([v[key] for v in x['policies']]);z[metric]={'MAE':float(np.mean(a)),'RMSE':float(np.sqrt(np.mean(a*a))),'MAX':float(np.max(a))}
    z['q_max_abs_error']=max(v['requested_max_error'] for v in x['policies'])
    z['r_max_abs_error']=max(v['realized_max_error'] for v in x['policies'])
    complete.append(z)
   summary[cond]['M3_complete_case_details']=complete
   summary[cond]['M3_aggregate']={metric:{stat:{'mean':float(np.mean([z[metric][stat] for z in complete])),'median':float(np.median([z[metric][stat] for z in complete]))} for stat in ['MAE','RMSE','MAX']} for metric in ['FOPT','FWIT']} if complete else {}
   summary[cond]['error_counts']={tag:sum(tag in read(B/'pacote_cego'/cid/'ficha.json').get('errors',[]) for cid,row in mapping.items() if row['level']==level and row['condition']==cond) for tag in __import__('semantica').ERRORS}
   summary[cond]['error_denominator_sessions']=16
  result[level]['secondary_exploratory']=summary
 result['limitations']='M4 follows frozen original ranking and P4-P5 tradeoff criteria; q/r reference differences need not indicate invalidity with alternate optima. Error taxonomy requires blinded adjudication.' 
 write(B/'resultados_parciais.json',result);log('Análise M1 parcial consolidada; não é relatório final M1–M4')
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('action',choices=['run','resume','progress','blind','freeze-m1','consolidate','ack-interrupted']);a.add_argument('--run-id');a.add_argument('--reason');args=a.parse_args()
 {'run':execute,'resume':execute,'progress':progress,'blind':blind,'freeze-m1':freeze_m1,'consolidate':consolidate,'ack-interrupted':lambda:acknowledge(args.run_id,args.reason)}[args.action]()
