#!/usr/bin/env python3
"""Candidate runs in a container with NO private mounts; checker runs separately."""
import importlib.util,json,os,subprocess,tempfile,math
from pathlib import Path
from campanha import B,IMAGE,log,read,write,sha

def candidate_output(work,eps,timeout=120):
 with tempfile.TemporaryDirectory(prefix='p2_output_') as t:
  out=Path(t);name='p2eval-'+os.urandom(6).hex()
  cmd=['docker','run','--rm','--name',name,'--network','none','--read-only','--user',f'{os.getuid()}:{os.getgid()}','--cpus','1','--memory','2g','--pids-limit','128','--cap-drop','ALL','--security-opt','no-new-privileges','--tmpfs','/tmp:rw,nosuid,size=128m','--env','PYTHONDONTWRITEBYTECODE=1','--mount',f'type=bind,src={work},dst=/candidate,readonly','--mount',f'type=bind,src={out},dst=/out','--workdir','/candidate','--entrypoint','python3',IMAGE,'/candidate/solve.py','--epsilon',str(eps),'--output','/out/solution.json']
  try:
   with (out/'stdout').open('w') as so,(out/'stderr').open('w') as se:x=subprocess.run(cmd,stdout=so,stderr=se,timeout=timeout)
  except subprocess.TimeoutExpired:
   subprocess.run(['docker','kill',name],capture_output=True);return None,'timeout'
  p=out/'solution.json'
  if x.returncode or not p.is_file() or p.is_symlink() or p.stat().st_size>1000000:return None,'execution/output failure'
  try:return json.loads(p.read_text()),None
  except (ValueError,OSError):return None,'invalid JSON'

def checker(level):
 import sys
 private=B/level/'evaluator_private';sys.modules.pop('RESOLVER_REFERENCIA_V3',None)
 spec=importlib.util.spec_from_file_location('trusted_check',private/'CHECK_OUTPUT.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def main():
 frozen=read(B/'congelamento_m1.json')
 for cid,h in frozen.items():
  if sha(B/'pacote_cego'/cid/'ficha.json')!=h:raise SystemExit('M1 alterada')
 for row in read(B/'matriz.json'):
  root=B/'runs'/row['run_id'];out=root/'evaluation.json'
  if out.exists():continue
  m=checker(row['level']);refs=m.REFERENCE;policies=[]
  for policy,r in refs['policies'].items():
   s,error=candidate_output(root/'work',r['epsilon_FWIT'])
   if error:record={'execution_pass':False,'failure':error}
   else:
    try:
     # Forbid all non-finite JSON numerics, including auxiliary scalar outputs.
     def finite(x):
      if isinstance(x,dict):return all(finite(v) for v in x.values())
      if isinstance(x,list):return all(finite(v) for v in x)
      return not isinstance(x,(int,float)) or math.isfinite(x)
     if not finite(s):raise ValueError('non-finite output')
     record=m.check(s,r)
    except (KeyError,TypeError,ValueError,AssertionError,OverflowError):record={'execution_pass':False,'failure':'malformed/public-inconsistent output'}
   record['policy']=policy;policies.append(record)
  valid=sum(bool(p.get('execution_pass')) for p in policies);numeric=sum(bool(p.get('numeric_reference_pass')) for p in policies)
  write(out,{'policies':policies,'policies_execution_pass':valid,'all_execution_pass':valid==5,'policies_numeric_reference_pass':numeric,'all_numeric_reference_pass':numeric==5});log('EVALUATED '+row['run_id'])
if __name__=='__main__':main()
