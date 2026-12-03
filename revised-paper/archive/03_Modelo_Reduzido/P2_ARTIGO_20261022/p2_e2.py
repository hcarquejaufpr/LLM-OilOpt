#!/usr/bin/env python3
"""P2-E2 reserved-test pipeline: stage, run and evaluate without refitting."""
import argparse,csv,datetime as dt,fcntl,hashlib,json,os,re,shutil,subprocess,sys,time
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
MANIFEST=HERE/'MATRIZ_P2_E1_E2.csv'
FREEZE=HERE/'P2_SURROGATES_CONGELADOS.json'
SOURCE=ROOT/'03_Modelo_Reduzido/OPM_NOVAS_SIMULACOES/EXECUCAO_UBUNTU_MILP_CANDIDATA_001'
CASES=HERE/'cases_e2'
STATUS=HERE/'status_p2_e2.json'; EVENTS=HERE/'events_p2_e2.jsonl'; LOCK=HERE/'p2_e2.lock'
INPUTS=('EGG_MODEL_ECL.DATA','ACTIVE.INC','mDARCY.INC','SCHEDULE_NEW.INC')
ROLE='E2_TESTE_RESERVADO'; EXPECTED=8; CPU=3; NICE=15; PRTERUN='/usr/bin/prterun'

def now(): return dt.datetime.now().astimezone().isoformat()
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def atomic_json(path,obj):
    tmp=path.with_suffix(path.suffix+'.tmp'); tmp.write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n'); os.replace(tmp,path)
def event(obj):
    with EVENTS.open('a') as f: f.write(json.dumps({'time':now(),**obj},ensure_ascii=False)+'\n'); f.flush(); os.fsync(f.fileno())
def rows():
    rr=[r for r in csv.DictReader(MANIFEST.open()) if r['role']==ROLE]
    assert len(rr)==EXPECTED and [r['case_id'] for r in rr]==[f'P2R{i:02d}' for i in range(1,9)]
    return rr

def make_inputs(row):
    out={n:(SOURCE/n).read_bytes() for n in INPUTS}
    schedule=out['SCHEDULE_NEW.INC'].decode()
    for i in range(1,9):
        value=float(row[f'INJECT{i}']); pat=rf"('INJECT{i}'\s+'WATER'\s+'OPEN'\s+'RATE'\s+)[\d.]+"
        schedule,n=re.subn(pat,lambda m:m.group(1)+f'{value:.6f}',schedule)
        assert n==1,(row['case_id'],i,n)
    out['SCHEDULE_NEW.INC']=schedule.encode(); return out

def stage():
    if CASES.exists(): raise FileExistsError('cases_e2/ já existe; preservar e não sobrescrever')
    rr=rows(); msha=digest(MANIFEST); fsha=digest(FREEZE)
    frozen=json.loads(FREEZE.read_text()); assert frozen['status']=='FROZEN_BEFORE_P2_E2' and frozen['training_n']==52
    for n in INPUTS:
        if not (SOURCE/n).is_file(): raise FileNotFoundError(SOURCE/n)
    for r in rr:
        total=sum(float(r[f'INJECT{i}']) for i in range(1,9)); assert total<=636.0+1e-9
        case=CASES/r['case_id']; case.mkdir(parents=True); inputs=make_inputs(r)
        for n,b in inputs.items(): (case/n).write_bytes(b)
        rec={'id':r['case_id'],'role':ROLE,'manifest_sha256':msha,'freeze_sha256':fsha,'source':str(SOURCE),
             'inputs_sha256':{n:hashlib.sha256(b).hexdigest() for n,b in inputs.items()}}
        (case/'staging_receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    out={'staged_e2':EXPECTED,'ids':[r['case_id'] for r in rr],'manifest_sha256':msha,'freeze_sha256':fsha,
         'surrogates_frozen_before_stage':True}
    atomic_json(HERE/'P2_E2_STAGING.json',out); print(json.dumps(out))

def flow_pids():
    p=subprocess.run(['pgrep','-x','flow','-a'],text=True,capture_output=True)
    return p.stdout.strip().splitlines() if p.returncode==0 else []
def outputs_complete(case):
    return all((case/n).is_file() and (case/n).stat().st_size for n in ('EGG_MODEL_ECL.SMSPEC','EGG_MODEL_ECL.UNSMRY','EGG_MODEL_ECL.ESMRY'))
def archive_attempt(case):
    a=case/'attempts'/('attempt_'+dt.datetime.now().strftime('%Y%m%dT%H%M%S_%f')); a.mkdir(parents=True)
    keep={'EGG_MODEL_ECL.DATA','ACTIVE.INC','mDARCY.INC','SCHEDULE_NEW.INC','staging_receipt.json','attempts'}
    for item in list(case.iterdir()):
        if item.name not in keep: shutil.move(str(item),str(a/item.name))
    return str(a)

def extract(row,case,st):
    import numpy as np
    from opm.io.ecl import ESmry
    s=ESmry(str(case/'EGG_MODEL_ECL.SMSPEC')); t=np.asarray(s['TIME'],float)
    if not len(t) or not np.all(np.diff(t)>0) or abs(t[-1]-3600)>1e-6: raise ValueError('Horizon/time validation failed')
    dtv=np.diff(np.r_[0,t]); req={f'INJECT{i}':float(row[f'INJECT{i}']) for i in range(1,9)}
    wells={}; deficit_total=0.0
    for i in range(1,9):
        w=f'INJECT{i}'; q=np.asarray(s[f'WWIR:{w}'],float); b=np.asarray(s[f'WBHP:{w}'],float)
        mean=float(dtv@q/3600); deficit=float(dtv@np.maximum(0,req[w]-q)); deficit_total+=deficit
        wells[w]={'requested':req[w],'realized_final':float(q[-1]),'realized_mean':mean,'WBHP_max':float(b.max()),
                  'time_ge419_9_days':float(dtv@(b>=419.9)),'derating_steps':int(np.count_nonzero(q<req[w]-1e-4)),
                  'deficit_volume_m3':deficit}
    result={'id':row['case_id'],'role':ROLE,'requested':req,'FOPT_final':float(s['FOPT'][-1]),
            'FWIT_final':float(s['FWIT'][-1]),'FWPT_final':float(s['FWPT'][-1]),'T_days':float(t[-1]),
            'report_steps':len(t),'wells':wells,'deficit_volume_total_m3':deficit_total,
            'exit_code':st['exit_code'],'duration_seconds':st['duration_seconds'],'start':st['start'],'end':st['end']}
    atomic_json(case/'metrics.json',result); return result

def run(retry_case=None):
    rr=rows(); lock=LOCK.open('a'); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if CPU not in os.sched_getaffinity(0): raise RuntimeError(f'CPU {CPU} unavailable')
    flow=shutil.which('flow')
    if not flow: raise RuntimeError('flow missing')
    if not Path(PRTERUN).is_file(): raise RuntimeError(f'prterun missing: {PRTERUN}')
    msha=digest(MANIFEST); fsha=digest(FREEZE)
    for r in rr:
        case=CASES/r['case_id']; rec=json.loads((case/'staging_receipt.json').read_text())
        if rec['manifest_sha256']!=msha or rec['freeze_sha256']!=fsha: raise RuntimeError('Frozen inputs mismatch: '+r['case_id'])
        for n,h in rec['inputs_sha256'].items():
            if digest(case/n)!=h: raise RuntimeError('Staged input changed: '+r['case_id']+'/'+n)
    status={'state':'running','planned_cases':EXPECTED,'completed_cases':[],'current_case':None,'manifest_sha256':msha,
            'freeze_sha256':fsha,'cpu_logical':CPU,'omp_threads':1,'nice':NICE,'started':now()}
    if STATUS.exists():
        old=json.loads(STATUS.read_text()); status['completed_cases']=old.get('completed_cases',[]); status['started']=old.get('started',status['started'])
    atomic_json(STATUS,status); event({'event':'runner_started','planned':EXPECTED})
    for r in rr:
        cid=r['case_id']; case=CASES/cid; sf=case/'run_status.json'
        if sf.exists():
            old=json.loads(sf.read_text())
            if old.get('exit_code')==0 and old.get('complete_outputs'):
                extract(r,case,old)
                if cid not in status['completed_cases']: status['completed_cases'].append(cid)
                continue
            if retry_case!=cid: raise RuntimeError(f'{cid} incompleto; diagnosticar e usar run --retry-case {cid}')
            if flow_pids(): raise RuntimeError('Flow ativo; não arquivando tentativa')
            event({'event':'retry_archived','id':cid,'archive':archive_attempt(case)})
        elif (case/'logs').exists(): raise RuntimeError(f'{cid} tem logs sem status; recusa rerun')
        if flow_pids(): raise RuntimeError('Outro Flow ativo no host')
        mem={}
        for line in Path('/proc/meminfo').read_text().splitlines():
            k,v=line.split(':',1); mem[k]=int(v.split()[0])*1024
        if mem['MemAvailable']<int(1.5*1024**3): raise RuntimeError('RAM disponível <1.5 GiB')
        if mem['SwapTotal']-mem['SwapFree']>int(3.8*1024**3): raise RuntimeError('swap usada >3.8 GiB')
        (case/'logs').mkdir(exist_ok=True)
        cmd=['nice','-n',str(NICE),PRTERUN,'--bind-to','none','-np','1','taskset','-c',str(CPU),flow,'EGG_MODEL_ECL.DATA']
        st={'id':cid,'role':ROLE,'start':now(),'command':cmd,'state':'running','manifest_sha256':msha,'freeze_sha256':fsha}
        atomic_json(sf,st); status.update(current_case=cid,updated=now()); atomic_json(STATUS,status); event({'event':'case_started','id':cid})
        env=os.environ.copy()
        for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_THREAD_LIMIT'): env[k]='1'
        env['OMP_DYNAMIC']='FALSE'; t0=time.monotonic()
        with (case/'logs/flow.stdout').open('x') as out,(case/'logs/flow.stderr').open('x') as err:
            p=subprocess.Popen(cmd,cwd=case,env=env,stdout=out,stderr=err,start_new_session=True); code=p.wait()
        st.update(end=now(),exit_code=code,duration_seconds=time.monotonic()-t0,complete_outputs=outputs_complete(case))
        st['state']='complete' if code==0 and st['complete_outputs'] else 'failed'; atomic_json(sf,st); event({'event':'case_finished','id':cid,'exit_code':code})
        if code!=0 or not st['complete_outputs']:
            status.update(state='paused_failure',current_case=cid,updated=now()); atomic_json(STATUS,status); raise RuntimeError(f'{cid} failed')
        if 'End of simulation' not in (case/'logs/flow.stdout').read_text(errors='replace'): raise RuntimeError(f'{cid}: missing End of simulation')
        extract(r,case,st); status['completed_cases'].append(cid); status.update(current_case=None,updated=now()); atomic_json(STATUS,status)
    status.update(state='complete',current_case=None,completed=EXPECTED,ended=now()); atomic_json(STATUS,status); event({'event':'campaign_complete','completed':EXPECTED})

def predict(coeff,q):
    z={i:(q[i]-70.0)/20.0 for i in range(2,9)}; y=coeff['intercept']
    for i in range(2,9): y += coeff[f'z_q{i}']*z[i] + coeff[f'z2_q{i}']*z[i]*z[i]
    return y

def evaluate():
    rr=rows(); st=json.loads(STATUS.read_text()); assert st['state']=='complete' and st['completed']==EXPECTED
    frozen=json.loads(FREEZE.read_text()); assert frozen['p2_e2_read_or_used'] is False
    cf=frozen['responses']['FOPT']['selected_coefficients']; cw=frozen['responses']['FWIT']['selected_coefficients']
    out=[]
    for r in rr:
        m=json.loads((CASES/r['case_id']/'metrics.json').read_text()); q={i:float(r[f'INJECT{i}']) for i in range(2,9)}
        pf=predict(cf,q); pw=predict(cw,q)
        out.append({'case_id':r['case_id'],'FOPT_OPM':m['FOPT_final'],'FOPT_pred':pf,'FOPT_error':pf-m['FOPT_final'],
                    'FWIT_OPM':m['FWIT_final'],'FWIT_pred':pw,'FWIT_error':pw-m['FWIT_final'],
                    'Qtotal_requested':sum(float(r[f'INJECT{i}']) for i in range(1,9)),
                    'deficit_volume_total_m3':m['deficit_volume_total_m3']})
    def stats(key):
        import math
        e=[x[key] for x in out]; return {'MAE':sum(abs(v) for v in e)/len(e),'RMSE':math.sqrt(sum(v*v for v in e)/len(e)),
                                        'max_abs':max(abs(v) for v in e),'mean_error':sum(e)/len(e)}
    summary={'status':'E2_EVALUATED_NO_REFIT','n':EXPECTED,'freeze_sha256':digest(FREEZE),'manifest_sha256':digest(MANIFEST),
             'FOPT':stats('FOPT_error'),'FWIT':stats('FWIT_error'),'refit_performed':False}
    with (HERE/'P2_E2_RESULTADOS.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    atomic_json(HERE/'P2_E2_AVALIACAO.json',summary)
    lines=['# Avaliação reservada P2-E2','',f'Casos: {EXPECTED}; **sem refit** após abrir o reservado.','',
           '|Resposta|MAE|RMSE|Máx. abs.|Viés médio|','|---|---:|---:|---:|---:|',
           f"|FOPT|{summary['FOPT']['MAE']:.3f}|{summary['FOPT']['RMSE']:.3f}|{summary['FOPT']['max_abs']:.3f}|{summary['FOPT']['mean_error']:+.3f}|",
           f"|FWIT|{summary['FWIT']['MAE']:.3f}|{summary['FWIT']['RMSE']:.3f}|{summary['FWIT']['max_abs']:.3f}|{summary['FWIT']['mean_error']:+.3f}|",'',
           '|Caso|FOPT OPM|FOPT pred.|Erro FOPT|FWIT OPM|FWIT pred.|Erro FWIT|',
           '|---|---:|---:|---:|---:|---:|---:|']
    for x in out:
        lines.append(f"|{x['case_id']}|{x['FOPT_OPM']:.3f}|{x['FOPT_pred']:.3f}|{x['FOPT_error']:+.3f}|{x['FWIT_OPM']:.3f}|{x['FWIT_pred']:.3f}|{x['FWIT_error']:+.3f}|")
    (HERE/'P2_E2_RELATORIO.md').write_text('\n'.join(lines)+'\n')
    print(json.dumps(summary,indent=2,ensure_ascii=False))

def main():
    ap=argparse.ArgumentParser(); sub=ap.add_subparsers(dest='cmd',required=True)
    sub.add_parser('stage'); r=sub.add_parser('run'); r.add_argument('--retry-case'); sub.add_parser('evaluate')
    a=ap.parse_args()
    if a.cmd=='stage': stage()
    elif a.cmd=='run': run(a.retry_case)
    elif a.cmd=='evaluate': evaluate()

if __name__=='__main__':
    try: main()
    except BaseException as e: print(repr(e),file=sys.stderr); sys.exit(1)
