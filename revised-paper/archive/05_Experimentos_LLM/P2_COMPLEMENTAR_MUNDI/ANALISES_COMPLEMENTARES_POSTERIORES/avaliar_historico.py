"""Post-hoc original decision procedure; no primary records modified."""
import sys,json,importlib.util,tempfile,shutil,subprocess,os,hashlib
from pathlib import Path
B=Path(__file__).resolve().parent.parent;sys.path.insert(0,str(B))
from campanha import IMAGE,write,read
from avaliar_numericamente import candidate_output
O=B.parent/'P2_V3_20261023';OUT=Path(__file__).resolve().parent
sp=importlib.util.spec_from_file_location('historical',O/'AVALIAR_SEMANTICA_CEGA_P2_V3.py');H=importlib.util.module_from_spec(sp);sp.loader.exec_module(H)
def sandbox_public(root):
 name='p2historical-'+os.urandom(5).hex()
 cmd=['docker','run','--rm','--name',name,'--network','none','--read-only','--user',f'{os.getuid()}:{os.getgid()}','--cpus','1','--memory','2g','--pids-limit','128','--cap-drop','ALL','--security-opt','no-new-privileges','--tmpfs','/tmp:rw,nosuid,size=128m','--env','PYTHONDONTWRITEBYTECODE=1','--mount',f'type=bind,src={root},dst=/candidate,readonly','--workdir','/candidate','--entrypoint','python3',IMAGE,'/candidate/B/public_tdd.py']
 try:
  r=subprocess.run(cmd,capture_output=True,text=True,timeout=180);return r.returncode==0,r.stdout+r.stderr
 except subprocess.TimeoutExpired:
  subprocess.run(['docker','kill',name],capture_output=True);return False,'timeout'
def extension(p,s):
 q=s['requested'];ys=s['regimes'];e=p['experimental_extension'];W=e['wells']
 return {'C26':set(ys)==set(W) and all(ys[w] in (0,1) for w in W),'C27':all((q[w]>=90-1e-5 if ys[w] else q[w]<=90+1e-5) for w in W),'C28':sum(ys.values())<=2,'C29':sum(q[w] for w in W)<=300+1e-5}
# No condition map is accessed; level comes from each blinded problem's extension.
for d in sorted((B/'pacote_cego').glob('C*')):
 if os.environ.get('P2_CANDIDATE') and d.name!=os.environ['P2_CANDIDATE']:continue
 out=OUT/'original_em_N1_N2'/f'{d.name}.json'
 if out.exists():continue
 problem=read(d/'problem.json');n2='experimental_extension' in problem;H.PUBLIC=d/'problem.json';extra={k:True for k in ['C26','C27','C28','C29']}
 ledger=read(B/'mascaramento_privado'/f'{d.name}.json')
 # Locate raw work only via exact artifact hashes, never a condition map.
 matches=[]
 for w in (B/'runs').glob('*/work'):
  if all((w/k).is_file() and hashlib.sha256((w/k).read_bytes()).hexdigest()==h for k,h in ledger['raw'].items()):matches.append(w)
 assert len(matches)==1
 raw=matches[0]
 def check(candidate):
  global extra
  with tempfile.TemporaryDirectory() as t:
   root=Path(t)
   for f in H.ARTIFACTS:
    if (candidate/f).exists():shutil.copyfile(candidate/f,root/f)
   (root/'shared').mkdir();shutil.copyfile(H.PUBLIC,root/'shared/problema_p2_public.json');(root/'B').mkdir();shutil.copyfile(O/'B/public_tdd.py',root/'B/public_tdd.py')
   p3,detail=sandbox_public(root);interface=True
   for e in problem['optimization']['epsilon_candidates']:
    s,error=candidate_output(root,e['epsilon_FWIT'])
    ok=not error and {'status','epsilon_FWIT','requested','realized','R','FOPT','FWIT','solver_gap'}<=set(s or {})
    interface=interface and ok
    if n2:
     try:ex=extension(problem,s)
     except (KeyError,TypeError,ValueError):ex={k:False for k in extra}
     extra={k:extra[k] and ex[k] for k in extra}
   failure='PASS' if p3 else ('clipping' if 'clipping inexato' in detail else 'FOPT_coherence' if 'FOPT incoerente' in detail else 'public_test_failed')
   return p3,interface,failure
 H.public_execution_check=check
 result=H.review(d.name,raw)
 if n2:
  for k,v in extra.items():result['criteria'].append(H.criterion(k,v,'Retrospective public output check for N2 extension; not proof of constraint presence'))
  failures=result['semantic_failure_criteria']+[k for k,v in extra.items() if not v]
  result['semantic_failure_criteria']=failures;result['semantic_pass']='FAIL' if failures else 'PASS'
 result['post_hoc']=True;result['original_primary_replaced']=False;write(out,result)
 print(d.name,result['semantic_pass'],flush=True)
