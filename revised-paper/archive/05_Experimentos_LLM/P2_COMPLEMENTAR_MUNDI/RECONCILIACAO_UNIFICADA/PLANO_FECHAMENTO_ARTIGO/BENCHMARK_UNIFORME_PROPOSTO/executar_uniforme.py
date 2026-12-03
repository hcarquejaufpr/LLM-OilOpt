#!/usr/bin/env python3
"""Proposed sequential OPM benchmark. Execution is blocked until explicit approval."""
import argparse,datetime,fcntl,hashlib,importlib.util,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
D=Path(__file__).resolve().parent;B=D.parents[2];REPO=B.parents[1]
def now():return datetime.datetime.now().astimezone().isoformat()
def load(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
 p.parent.mkdir(parents=True,exist_ok=True);t=p.with_suffix('.tmp');t.write_text(json.dumps(v,indent=2)+'\n');t.replace(p)
def log(s):
 line=now()+' '+s;print(line,flush=True)
 with (D/'progresso.log').open('a') as f:f.write(line+'\n')
def resources():
 mem={k:int(v.split()[0])*1024 for k,v in (l.split(':',1) for l in Path('/proc/meminfo').read_text().splitlines())}
 return {'time':now(),'cpu_affinity':sorted(os.sched_getaffinity(0)),'RAM_available':mem['MemAvailable'],'swap_free':mem['SwapFree'],'disk_free':shutil.disk_usage(D).free,'loadavg':os.getloadavg()}
def preflight():
 r=resources()
 if r['RAM_available']<int(2.5*1024**3) or r['swap_free']<1024**3 or r['disk_free']<2*1024**3:raise SystemExit('Recursos abaixo do mínimo: RAM2.5GiB, swap livre1GiB, disco2GiB')
 if subprocess.run(['pgrep','-x','flow'],capture_output=True).returncode==0:raise SystemExit('Há Flow ativo; não iniciar concorrência')
 test=['systemd-run','--user','--scope','--quiet','-p','CPUQuota=100%','-p','MemoryMax=2G','-p','MemorySwapMax=0','-p','TasksMax=128','/usr/bin/true']
 if subprocess.run(test,capture_output=True).returncode:raise SystemExit('Limites systemd indisponíveis; não usar fallback sem limites')
 return r
def helper():
 p=REPO/'03_Modelo_Reduzido/P2_ARTIGO_20261022/VALIDACAO_FISICA_POS_OTIMIZACAO_P2_V3_20261025/executar_validacao_p2_v3.py'
 sp=importlib.util.spec_from_file_location('opm_readonly_helpers',p);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);return m
def status(family):
 root=D/'execucoes'/family
 for e in load(D/f'PLANO_{family}.json')['cases']:
  p=root/e['policy']/'checkpoint.json';print(e['policy'],load(p)['state'] if p.exists() else e['action'])
def execute(family):
 auth=load(D/'AUTORIZACAO.json');planfile=D/f'PLANO_{family}.json'
 if auth.get('authorized') is not True or auth.get('family')!=family or auth.get('plan_sha256')!=sha(planfile):raise SystemExit('BLOQUEADO: aguardar aprovação explícita do plano e da família por Henrique')
 plan=load(planfile);lock=(D/'executor.lock').open('w');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 for name,h in load(D/'FONTES_SHA256.json').items():
  if sha(Path(name))!=h:raise SystemExit('Fonte alterada: '+name)
 ref=Path(plan['reference']);ref=ref if ref.is_absolute() else REPO/ref
 if sha(ref)!=plan['reference_sha256']:raise SystemExit('Referência alterada')
 m=helper();signal.signal(signal.SIGTERM,lambda *_:(_ for _ in ()).throw(KeyboardInterrupt()))
 for case in plan['cases']:
  p=case['policy'];root=D/'execucoes'/family/p;cp=root/'checkpoint.json'
  if cp.exists():
   old=load(cp)
   if old['state'] in ['finished','reused']:log('SKIP '+p);continue
   if old['state']!='prepared':raise SystemExit('Incidente em '+p+' preservado; decisão manual antes de retomar')
  root.mkdir(parents=True,exist_ok=True)
  if case['action']=='REUSE_EXISTING':
   inv=next(r for r in load(D/'INVENTARIO_UNIFORMES.json')['uniform_rows'] if r['case_id']=='egg-baseline')
   save(cp,{'state':'reused','source':inv,'requested':case['q'],'plan_sha256':sha(planfile)});log('REUSED '+p);continue
  r=preflight();save(root/'recursos.json',r);stage=root/'caso';unit='opm-uniforme-'+family.lower()+'-'+p.lower()
  if not stage.exists():
   save(cp,{'state':'prepared','plan_sha256':sha(planfile),'q':case['q']});stage.mkdir()
   for n in ['EGG_MODEL_ECL.DATA','ACTIVE.INC','mDARCY.INC']:shutil.copyfile(m.TEMPLATE/n,stage/n)
   (stage/'SCHEDULE_NEW.INC').write_text(m.make_schedule([case['q'][f'INJECT{i}'] for i in range(1,9)]))
   save(root/'staging.json',{'q':case['q'],'inputs_sha256':{x.name:sha(x) for x in stage.iterdir() if x.is_file()},'plan_sha256':sha(planfile)})
  staging=load(root/'staging.json')
  if staging['plan_sha256']!=sha(planfile):raise SystemExit('Staging de outra versão')
  for n,h in staging['inputs_sha256'].items():
   if sha(stage/n)!=h:raise SystemExit('Staging alterado')
  if list(stage.glob('*.SMSPEC')):raise SystemExit('Saída prévia sem conclusão; não repetir '+p)
  core=max(os.sched_getaffinity(0));cmd=['systemd-run','--user','--scope','--quiet','--unit',unit,'-p','CPUQuota=100%','-p','MemoryMax=2G','-p','MemorySwapMax=0','-p','TasksMax=128','nice','-n','15','taskset','-c',str(core),'mpirun','-np','1',str(m.FLOW),'EGG_MODEL_ECL.DATA']
  env=dict(os.environ);env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMPI_MCA_btl='^uct',TMPDIR=str(root.resolve()))
  rec={'state':'running','started':now(),'command':cmd,'plan_sha256':sha(planfile),'q':case['q']};save(cp,rec);log('START '+p);start=time.monotonic()
  try:
   with (root/'flow.stdout').open('w') as so,(root/'flow.stderr').open('w') as se:x=subprocess.run(cmd,cwd=stage,env=env,stdout=so,stderr=se,timeout=3600)
   if x.returncode:raise RuntimeError('OPM/systemd exit='+str(x.returncode))
   z=m.extract(stage,p)
   save(root/'resultado.json',{'physical':z,'checks':{'horizon_3600':abs(z['horizon_days']-3600)<1e-6,'WBHP_420':all(v['WBHP_max_barsa']<=420+1e-3 for v in z['wells'].values())},'requested':case['q'],'requested_total':sum(case['q'].values()),'outputs_sha256':{f.name:sha(f) for f in stage.glob('EGG_MODEL_ECL.*') if f.is_file()}})
   rec.update(state='finished',ended=now(),wall_seconds=time.monotonic()-start);save(cp,rec);log('FINISHED '+p)
  except BaseException as e:
   subprocess.run(['systemctl','--user','kill','--signal=SIGTERM',unit+'.scope'],capture_output=True)
   rec.update(state='interrupted' if isinstance(e,(KeyboardInterrupt,subprocess.TimeoutExpired)) else 'failed',ended=now(),reason=str(e));save(cp,rec);log('STOP '+p+' '+type(e).__name__);raise
 log('BENCHMARK ENCERRADO '+family)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('action',choices=['resources','status','execute','resume']);a.add_argument('--family',choices=['N0','N2'],default='N0');x=a.parse_args()
 if x.action=='resources':print(json.dumps(resources(),indent=2))
 elif x.action=='status':status(x.family)
 else:execute(x.family)
