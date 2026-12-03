#!/usr/bin/env python3
"""Sequential, restartable runner for the 12 P2-E1 cases only. Never executes E2."""
import argparse,csv,datetime as dt,fcntl,hashlib,json,os,shutil,subprocess,sys,time
from pathlib import Path

HERE=Path(__file__).resolve().parent
MANIFEST=HERE/'MATRIZ_P2_E1_E2.csv';CASES=HERE/'cases'
STATUS=HERE/'status_p2_e1.json';EVENTS=HERE/'events_p2_e1.jsonl';LOCK=HERE/'p2_e1.lock'
CPU=3;NICE=15;PRTERUN='/usr/bin/prterun';ROLE='E1_CALIBRACAO_OFAT';EXPECTED=12

def now(): return dt.datetime.now().astimezone().isoformat()
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def atomic_json(path,obj):
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n');os.replace(tmp,path)
def event(obj):
    with EVENTS.open('a') as f:f.write(json.dumps({'time':now(),**obj},ensure_ascii=False)+'\n');f.flush();os.fsync(f.fileno())
def rows():
    allrows=list(csv.DictReader(MANIFEST.open()))
    e1=[r for r in allrows if r['role']==ROLE]
    assert len(e1)==EXPECTED and len([r for r in allrows if r['role']=='E2_TESTE_RESERVADO'])==8
    return e1
def flow_pids():
    p=subprocess.run(['pgrep','-x','flow','-a'],text=True,capture_output=True)
    return p.stdout.strip().splitlines() if p.returncode==0 else []
def outputs_complete(case):
    return all((case/n).is_file() and (case/n).stat().st_size for n in ('EGG_MODEL_ECL.SMSPEC','EGG_MODEL_ECL.UNSMRY','EGG_MODEL_ECL.ESMRY'))
def archive_attempt(case):
    a=case/'attempts'/('attempt_'+dt.datetime.now().strftime('%Y%m%dT%H%M%S_%f'));a.mkdir(parents=True)
    keep={'EGG_MODEL_ECL.DATA','ACTIVE.INC','mDARCY.INC','SCHEDULE_NEW.INC','staging_receipt.json','attempts'}
    for item in list(case.iterdir()):
        if item.name not in keep: shutil.move(str(item),str(a/item.name))
    return str(a)

def extract(row,case,st):
    import numpy as np
    from opm.io.ecl import ESmry
    s=ESmry(str(case/'EGG_MODEL_ECL.SMSPEC'));t=np.asarray(s['TIME'],float)
    if not len(t) or not np.all(np.diff(t)>0) or abs(t[-1]-3600)>1e-6: raise ValueError('Horizon/time validation failed')
    dtv=np.diff(np.r_[0,t])
    req={f'INJECT{i}':float(row[f'INJECT{i}']) for i in range(1,9)}
    wells={}; deficit_total=0.0
    for i in range(1,9):
        w=f'INJECT{i}';q=np.asarray(s[f'WWIR:{w}'],float);b=np.asarray(s[f'WBHP:{w}'],float)
        mean=float(dtv@q/3600); deficit=float(dtv@np.maximum(0,req[w]-q)); deficit_total+=deficit
        wells[w]={
          'requested':req[w],'realized_final':float(q[-1]),'realized_mean':mean,
          'WBHP_max':float(b.max()),'time_ge419_9_days':float(dtv@(b>=419.9)),
          'derating_steps':int(np.count_nonzero(q<req[w]-1e-4)),
          'deficit_volume_m3':deficit
        }
    result={
      'id':row['case_id'],'role':row['role'],'requested':req,
      'FOPT_final':float(s['FOPT'][-1]),'FWIT_final':float(s['FWIT'][-1]),'FWPT_final':float(s['FWPT'][-1]),
      'T_days':float(t[-1]),'report_steps':len(t),'wells':wells,'deficit_volume_total_m3':deficit_total,
      'exit_code':st['exit_code'],'duration_seconds':st['duration_seconds'],'start':st['start'],'end':st['end'],
      'outputs':{}
    }
    for n in ('EGG_MODEL_ECL.DATA','ACTIVE.INC','mDARCY.INC','SCHEDULE_NEW.INC','EGG_MODEL_ECL.SMSPEC','EGG_MODEL_ECL.UNSMRY','EGG_MODEL_ECL.ESMRY','logs/flow.stdout','logs/flow.stderr'):
        p=case/n;result['outputs'][n]={'bytes':p.stat().st_size,'sha256':digest(p)}
    atomic_json(case/'metrics.json',result)
    return result

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--retry-case');args=ap.parse_args()
    rr=rows();lock=LOCK.open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if CPU not in os.sched_getaffinity(0): raise RuntimeError(f'CPU {CPU} unavailable')
    flow=shutil.which('flow')
    if not flow: raise RuntimeError('flow missing')
    if not Path(PRTERUN).is_file(): raise RuntimeError(f'prterun missing: {PRTERUN}')
    msha=digest(MANIFEST)
    for r in rr:
        case=CASES/r['case_id'];receipt=json.loads((case/'staging_receipt.json').read_text())
        if receipt['manifest_sha256']!=msha: raise RuntimeError('Manifest/staging mismatch: '+r['case_id'])
        for n,h in receipt['inputs_sha256'].items():
            if digest(case/n)!=h: raise RuntimeError('Staged input changed: '+r['case_id']+'/'+n)
    status={'state':'running','planned_cases':EXPECTED,'completed_cases':[],'current_case':None,
            'manifest_sha256':msha,'cpu_logical':CPU,'omp_threads':1,'nice':NICE,'started':now()}
    if STATUS.exists():
        old=json.loads(STATUS.read_text());status['completed_cases']=old.get('completed_cases',[]);status['started']=old.get('started',status['started'])
    atomic_json(STATUS,status);event({'event':'runner_started','planned':EXPECTED})
    for r in rr:
        cid=r['case_id'];case=CASES/cid;sf=case/'run_status.json'
        if sf.exists():
            old=json.loads(sf.read_text())
            if old.get('exit_code')==0 and old.get('complete_outputs'):
                extract(r,case,old)
                if cid not in status['completed_cases']: status['completed_cases'].append(cid)
                continue
            if args.retry_case!=cid: raise RuntimeError(f'{cid} incompleto; diagnosticar e usar --retry-case {cid}')
            if flow_pids(): raise RuntimeError('Flow ativo; não arquivando tentativa')
            event({'event':'retry_archived','id':cid,'archive':archive_attempt(case)})
        elif (case/'logs').exists(): raise RuntimeError(f'{cid} tem logs sem status; recusa rerun')
        if flow_pids(): raise RuntimeError('Outro Flow ativo no host')
        mem={}
        for line in Path('/proc/meminfo').read_text().splitlines():
            k,v=line.split(':',1);mem[k]=int(v.split()[0])*1024
        if mem['MemAvailable']<int(1.5*1024**3): raise RuntimeError('RAM disponível <1.5 GiB')
        if mem['SwapTotal']-mem['SwapFree']>int(3.8*1024**3): raise RuntimeError('swap usada >3.8 GiB')
        (case/'logs').mkdir(exist_ok=True)
        cmd=['nice','-n',str(NICE),PRTERUN,'--bind-to','none','-np','1','taskset','-c',str(CPU),flow,'EGG_MODEL_ECL.DATA']
        st={'id':cid,'role':ROLE,'start':now(),'command':cmd,'state':'running','manifest_sha256':msha}
        atomic_json(sf,st);status.update(current_case=cid,updated=now());atomic_json(STATUS,status);event({'event':'case_started','id':cid})
        env=os.environ.copy()
        for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_THREAD_LIMIT'): env[k]='1'
        env['OMP_DYNAMIC']='FALSE'
        t0=time.monotonic()
        with (case/'logs/flow.stdout').open('x') as out,(case/'logs/flow.stderr').open('x') as err:
            p=subprocess.Popen(cmd,cwd=case,env=env,stdout=out,stderr=err,start_new_session=True);code=p.wait()
        st.update(end=now(),exit_code=code,duration_seconds=time.monotonic()-t0,complete_outputs=outputs_complete(case))
        st['state']='complete' if code==0 and st['complete_outputs'] else 'failed';atomic_json(sf,st);event({'event':'case_finished','id':cid,'exit_code':code})
        if code!=0 or not st['complete_outputs']:
            status.update(state='paused_failure',current_case=cid,updated=now());atomic_json(STATUS,status);raise RuntimeError(f'{cid} failed')
        if 'End of simulation' not in (case/'logs/flow.stdout').read_text(errors='replace'):
            raise RuntimeError(f'{cid}: missing End of simulation')
        extract(r,case,st);status['completed_cases'].append(cid);status.update(current_case=None,updated=now());atomic_json(STATUS,status)
    status.update(state='complete',current_case=None,completed=EXPECTED,ended=now());atomic_json(STATUS,status);event({'event':'campaign_complete','completed':EXPECTED})

if __name__=='__main__':
    try: main()
    except BaseException as e:
        try:
            old=json.loads(STATUS.read_text()) if STATUS.exists() else {}
            old.update(state='paused_error',error=repr(e),updated=now());atomic_json(STATUS,old);event({'event':'runner_error','error':repr(e)})
        except Exception: pass
        print(repr(e),file=sys.stderr);sys.exit(1)
