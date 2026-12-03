#!/usr/bin/env python3
"""Sequential, restartable Stage 2 Flow runner. No fitting or model selection."""
import argparse, csv, datetime as dt, fcntl, hashlib, json, os, shutil, signal, subprocess, sys, time
from pathlib import Path

HERE=Path(__file__).resolve().parent
MANIFEST=HERE/'matriz_etapa2.csv'; CASES=HERE/'cases'; STATUS=HERE/'status.json'; EVENTS=HERE/'events.jsonl'
LOCK=HERE/'stage2.lock'; CPU=3; NICE=15
PRTERUN='/usr/bin/prterun'

def now(): return dt.datetime.now().astimezone().isoformat()
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def atomic_json(path,obj):
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n');os.replace(tmp,path)
def event(obj):
    with EVENTS.open('a') as f:f.write(json.dumps({'time':now(),**obj},ensure_ascii=False)+'\n');f.flush();os.fsync(f.fileno())
def load_rows(): return list(csv.DictReader(MANIFEST.open()))
def flow_pids():
    p=subprocess.run(['pgrep','-x','flow','-a'],text=True,capture_output=True)
    return p.stdout.strip().splitlines() if p.returncode==0 else []
def outputs_complete(case): return all((case/n).is_file() and (case/n).stat().st_size for n in ('EGG_MODEL_ECL.SMSPEC','EGG_MODEL_ECL.UNSMRY','EGG_MODEL_ECL.ESMRY'))
def archive_attempt(case):
    archive=case/'attempts'/('attempt_'+dt.datetime.now().strftime('%Y%m%dT%H%M%S_%f'));archive.mkdir(parents=True)
    keep={'EGG_MODEL_ECL.DATA','ACTIVE.INC','mDARCY.INC','SCHEDULE_NEW.INC','staging_receipt.json','attempts'}
    for item in list(case.iterdir()):
        if item.name not in keep: shutil.move(str(item),str(archive/item.name))
    return str(archive)
def extract_case(row,case,status):
    import numpy as np
    from opm.io.ecl import ESmry
    s=ESmry(str(case/'EGG_MODEL_ECL.SMSPEC')); t=np.asarray(s['TIME'],float)
    if not len(t) or not np.all(np.diff(t)>0) or abs(t[-1]-3600)>1e-6: raise ValueError('Horizon/time validation failed')
    d=np.diff(np.r_[0,t]); result={'id':row['id'],'role':row['role'],'q1_to_q8_solicitadas':[float(row[f'q{i}']) for i in range(1,9)],'FOPT_final':float(s['FOPT'][-1]),'FWIT_final':float(s['FWIT'][-1]),'FWPT_final':float(s['FWPT'][-1]),'WBHP_max':None,'WBHP_max_by_well':{},'tempo_dias_ge419_9_por_poco':{},'fracao_ge419_9_por_poco':{},'q1_to_q8_realizados_finais':{},'exit_code':status['exit_code'],'duration_seconds':status['duration_seconds'],'start':status['start'],'end':status['end'],'outputs':{},'logs':{'stdout':str(case/'logs/flow.stdout'),'stderr':str(case/'logs/flow.stderr')}}
    for i in range(1,9):
        well=f'INJECT{i}';q=np.asarray(s[f'WWIR:{well}'],float);b=np.asarray(s[f'WBHP:{well}'],float)
        result['q1_to_q8_realizados_finais'][well]=float(q[-1]);result['WBHP_max_by_well'][well]=float(b.max())
        near=float(d@(b>=419.9));result['tempo_dias_ge419_9_por_poco'][well]=near;result['fracao_ge419_9_por_poco'][well]=near/float(t[-1])
    result['WBHP_max']=max(result['WBHP_max_by_well'].values())
    for n in ('EGG_MODEL_ECL.DATA','ACTIVE.INC','mDARCY.INC','SCHEDULE_NEW.INC','EGG_MODEL_ECL.SMSPEC','EGG_MODEL_ECL.UNSMRY','EGG_MODEL_ECL.ESMRY','logs/flow.stdout','logs/flow.stderr'):
        p=case/n;result['outputs'][n]={'bytes':p.stat().st_size,'sha256':digest(p)}
    atomic_json(case/'metrics.json',result)
    rows=[]
    for i in range(1,9):
        well=f'INJECT{i}';rows.append({'id':row['id'],'role':row['role'],'well':well,'q_requested':float(row[f'q{i}']),'q_realized_final':result['q1_to_q8_realizados_finais'][well],'FOPT_final':result['FOPT_final'],'FWIT_final':result['FWIT_final'],'FWPT_final':result['FWPT_final'],'WBHP_max':result['WBHP_max_by_well'][well],'time_ge419_9_days':result['tempo_dias_ge419_9_por_poco'][well],'fraction_ge419_9':result['fracao_ge419_9_por_poco'][well],'exit_code':status['exit_code'],'duration_seconds':status['duration_seconds'],'start':status['start'],'end':status['end']})
    # Rebuild the compact index atomically, so restart cannot duplicate/drop rows.
    all_rows=[]
    for mf in sorted(CASES.glob('*/metrics.json')):
        m=json.loads(mf.read_text())
        for i in range(1,9):
            well=f'INJECT{i}';all_rows.append({'id':m['id'],'role':m['role'],'well':well,'q_requested':m['q1_to_q8_solicitadas'][i-1],'q_realized_final':m['q1_to_q8_realizados_finais'][well],'FOPT_final':m['FOPT_final'],'FWIT_final':m['FWIT_final'],'FWPT_final':m['FWPT_final'],'WBHP_max':m['WBHP_max_by_well'][well],'time_ge419_9_days':m['tempo_dias_ge419_9_por_poco'][well],'fraction_ge419_9':m['fracao_ge419_9_por_poco'][well],'exit_code':m['exit_code'],'duration_seconds':m['duration_seconds'],'start':m['start'],'end':m['end']})
    f=HERE/'resultados_por_poco.csv';tmp=f.with_suffix('.csv.tmp')
    with tmp.open('w',newline='') as out:
        w=csv.DictWriter(out,fieldnames=list(all_rows[0]));w.writeheader();w.writerows(all_rows);out.flush();os.fsync(out.fileno())
    os.replace(tmp,f)
    return result

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--retry-case');args=ap.parse_args()
    rows=load_rows();assert len(rows)==35
    lock=LOCK.open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if not os.path.exists('/proc/1/status'):raise RuntimeError('Host process inventory unavailable')
    if CPU not in os.sched_getaffinity(0):raise RuntimeError(f'CPU {CPU} unavailable')
    flow=shutil.which('flow')
    if not flow:raise RuntimeError('flow missing')
    if not Path(PRTERUN).is_file():raise RuntimeError(f'prterun missing: {PRTERUN}')
    # Verify every staged hash and manifest identity before any run.
    msha=digest(MANIFEST)
    for r in rows:
        case=CASES/r['id'];receipt=json.loads((case/'staging_receipt.json').read_text())
        if receipt['manifest_sha256']!=msha:raise RuntimeError('Manifest/staging hash mismatch: '+r['id'])
        for n,h in receipt['inputs_sha256'].items():
            if digest(case/n)!=h:raise RuntimeError('Staged input changed: '+r['id']+'/'+n)
    status={'service':'tmux:opm_etapa2_20261019','runner_pid':os.getpid(),'manifest_sha256':msha,'flow':flow,'cpu_logical':CPU,'omp_threads':1,'nice':NICE,'planned_cases':35,'completed_cases':[],'current_case':None,'state':'running','started':now()}
    if STATUS.exists():
        old=json.loads(STATUS.read_text());status.update(completed_cases=old.get('completed_cases',[]),started=old.get('started',status['started']))
    event({'event':'runner_started','pid':os.getpid(),'manifest_sha256':msha,'flow':flow,'launcher':PRTERUN,'omp_threads':1})
    atomic_json(STATUS,status)
    for r in rows:
        cid=r['id'];case=CASES/cid;stfile=case/'run_status.json'
        if stfile.exists():
            old=json.loads(stfile.read_text())
            if old.get('exit_code')==0 and old.get('complete_outputs'):
                extract_case(r,case,old)
                if cid not in status['completed_cases']:status['completed_cases'].append(cid)
                continue
            if args.retry_case!=cid: raise RuntimeError(f'{cid} incompleto; diagnosticar e retomar com --retry-case {cid}')
            if flow_pids():raise RuntimeError('Flow ativo; não arquivando tentativa')
            archive=archive_attempt(case);event({'event':'retry_archived','id':cid,'archive':archive})
        elif (case/'logs').exists(): raise RuntimeError(f'{cid} tem logs sem status; recusa rerun')
        if flow_pids():raise RuntimeError('Outro Flow ativo no host; campanha pausada sem interferir nele')
        mem={}
        for line in Path('/proc/meminfo').read_text().splitlines():
            k,v=line.split(':',1);mem[k]=int(v.split()[0])*1024
        swap=mem['SwapTotal']-mem['SwapFree']
        if mem['MemAvailable']<int(1.5*1024**3):raise RuntimeError('Preflight pausou: RAM disponível <1.5 GiB')
        if swap>int(3.8*1024**3):raise RuntimeError('Preflight pausou: swap >3.8 GiB')
        (case/'logs').mkdir(exist_ok=True)
        started=now();t0=time.monotonic();cmd=['nice','-n',str(NICE),PRTERUN,'--bind-to','none','-np','1','taskset','-c',str(CPU),flow,'EGG_MODEL_ECL.DATA']
        status.update(current_case=cid,current_role=r['role'],completed=len(status['completed_cases']),updated=now());atomic_json(STATUS,status)
        case_status={'id':cid,'role':r['role'],'requested':{f'q{i}':float(r[f'q{i}']) for i in range(1,9)},'start':started,'command':cmd,'flow':flow,'launcher':PRTERUN,'mpi_processes':1,'cpu_logical':CPU,'omp_threads':1,'nice':NICE,'manifest_sha256':msha,'pid':None,'state':'running'}
        atomic_json(stfile,case_status);event({'event':'case_started','id':cid,'role':r['role'],'pid':os.getpid(),'command':cmd})
        env=os.environ.copy();env['OMP_NUM_THREADS']='1';env['OPENBLAS_NUM_THREADS']='1';env['MKL_NUM_THREADS']='1'
        env['OMP_THREAD_LIMIT']='1';env['OMP_DYNAMIC']='FALSE'
        with (case/'logs/flow.stdout').open('x') as stdout,(case/'logs/flow.stderr').open('x') as stderr:
            p=subprocess.Popen(cmd,cwd=case,env=env,stdout=stdout,stderr=stderr,start_new_session=True);case_status['pid']=p.pid;atomic_json(stfile,case_status)
            code=p.wait()
        dur=time.monotonic()-t0;complete=outputs_complete(case)
        case_status.update(end=now(),exit_code=code,duration_seconds=dur,complete_outputs=complete,state='complete' if code==0 and complete else 'failed')
        atomic_json(stfile,case_status);event({'event':'case_finished','id':cid,'exit_code':code,'complete_outputs':complete,'duration_seconds':dur})
        if code!=0 or not complete:
            status.update(state='paused_failure',current_case=cid,updated=now());atomic_json(STATUS,status);raise RuntimeError(f'{cid} failed; inspect case logs, then resume only this ID')
        extract_case(r,case,case_status)
        status['completed_cases'].append(cid);status.update(current_case=None,current_role=None,completed=len(status['completed_cases']),updated=now());atomic_json(STATUS,status)
        # TESTE RESERVADO is executed only after every calibration case and is never read for selection.
    status.update(state='complete',current_case=None,ended=now(),completed=35);atomic_json(STATUS,status);event({'event':'campaign_complete','completed':35})

if __name__=='__main__':
    try:main()
    except BaseException as e:
        try:
            old=json.loads(STATUS.read_text()) if STATUS.exists() else {}
            old.update(state='paused_error',error=repr(e),updated=now());atomic_json(STATUS,old);event({'event':'runner_error','error':repr(e)})
        except Exception:pass
        print(repr(e),file=sys.stderr);sys.exit(1)
