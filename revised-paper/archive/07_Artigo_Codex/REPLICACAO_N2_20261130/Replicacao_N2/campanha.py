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
 if not p.exists() or not read(p).get('ready') or not read(p).get('approved'):raise SystemExit('BLOCKED: gate.json não aprova a campanha; consulte ESTADO_PREPARACAO.md')
 if sha(B/'freeze.json')!=read(p)['freeze_sha256']:raise SystemExit('Manifesto de congelamento alterado')
 auth=read(B/'AUTORIZACAO_COMPLEMENTAR.json')
 if not auth.get('authorized') or auth.get('sessions')!=80:raise SystemExit('Escopo de autorização inválido')
 rows=read(B/'matriz.json')
 if len(rows)!=80 or len({r['run_id'] for r in rows})!=80:raise SystemExit('Matriz inválida')
 for level in ['N2']:
  sequences=[''.join(r['condition'] for r in rows if r['level']==level and r['pair']==i) for i in range(1,41)]
  if sequences.count('AB')!=20 or sequences.count('BA')!=20:raise SystemExit('Balanceamento inválido')
 for name,digest in read(B/'freeze.json').items():
  if sha(B/name)!=digest:raise SystemExit('BLOCKED: hash divergente '+name)
def seal(root):
 entries={}
 for p in sorted(root.rglob('*')):
  if p.is_symlink():continue
  if p.is_file() and p.name!='SHA256.json':entries[str(p.relative_to(root))]=sha(p)
 write(root/'SHA256.json',entries)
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
 if not shutil.which('codex'):raise SystemExit('Codex CLI ausente no PATH')
 subprocess.run(['codex','--version'],check=True)
 subprocess.run(['codex','login','status'],check=True)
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
  log('START '+row['run_id']);name='n2rep-'+row['run_id'].lower()
  cmd=['codex','exec','--json','--ephemeral','--ignore-user-config','--ignore-rules','--skip-git-repo-check','-s','workspace-write','-m','gpt-6-sol','-c','model_reasoning_effort=medium','-c','sandbox_workspace_write.network_access=false','-']
  start=time.monotonic()
  try:
   with (root/'events.jsonl').open('w') as out,(root/'stderr.log').open('w') as err:
    x=subprocess.run(cmd,cwd=work,input=(work/prompt).read_bytes(),stdout=out,stderr=err,timeout=1800);code=x.returncode
  except subprocess.TimeoutExpired:code=124
  changed=[f for f in files if not (work/f).is_file() or sha(work/f)!=read(cp)['inputs'][f]]
  service_error=False
  for line in (root/'events.jsonl').read_text(errors='replace').splitlines():
   try:
    event=json.loads(line)
    if event.get('type') in ['error','turn.failed']:service_error=True
   except ValueError:pass
  state='finished' if code==0 and not service_error else 'failed' 
  write(cp,dict(read(cp),state=state,exit_code=code,wall_seconds=time.monotonic()-start,changed_inputs=changed))
  seal(root)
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
 incident={'run_id':run_id,'reason':reason,'timestamp':time.time(),'checkpoint_before':old,'outcome':'interrupted; never retry'}
 write(B/'incidentes'/f'{run_id}.json',incident)
 write(cp,dict(old,state='interrupted',incident=reason));seal(cp.parent);log('INTERRUPTED '+run_id+' '+reason)

def approve():
 # Explicit local approval after reading the protocol. No session is started here.
 write(B/'AUTORIZACAO_COMPLEMENTAR.json',{'authorized':True,'sessions':80})
 write(B/'gate.json',{'ready':True,'approved':True,'freeze_sha256':sha(B/'freeze.json')})
 gate()
 print('Protocolo aprovado e hashes verificados.')
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('action',choices=['run','progress','approve','verify','ack-interrupted']);a.add_argument('--run-id');a.add_argument('--reason');args=a.parse_args()
 {'run':execute,'progress':progress,'approve':approve,'verify':gate,'ack-interrupted':lambda:acknowledge(args.run_id,args.reason)}[args.action]()
