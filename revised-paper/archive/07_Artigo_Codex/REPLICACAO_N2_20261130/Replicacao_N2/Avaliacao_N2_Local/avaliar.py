#!/usr/bin/env python3
"""Post-generation controller; never imports candidate Python on host."""
import argparse, csv, hashlib, json, os, re, secrets, shutil, stat, subprocess, sys, time
from pathlib import Path
from collections import Counter
D=Path(__file__).resolve().parent; B=D.parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(B))
from check_output import check, expected
A=D/'avaliacao'; C=A/'cegos'; M=A/'mapa_restrito.json'
IMAGE='pilot-ab-solver:py314-scipy1181'
EXPECTED={'check_output.py':'88f616f061bc148e4b7188a0178f873ee4fe3a781f995e77ad40e680ecbab34c','worker.py':'64456ad26419f0e2bdf1936b25aa8b344507dedd8e7c58f1b1a80dec19020bd2','N2.json':'e5dd7c1a89d87f5220a8bfbeba42f174bb10cee5f4d223f21b99c6682bfb222b'}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    if p.is_symlink() or not p.is_file() or p.stat().st_size>4*1024**2:raise ValueError('missing/unsafe/oversized '+p.name)
    return json.loads(p.read_text())
def write(p,v):
    t=p.with_suffix('.tmp');t.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n');t.replace(p)
def verify():
    for f,h in EXPECTED.items():
        if sha(B/f)!=h:raise SystemExit('Hash divergente '+f)
    if sha(B/'private/reference.json')!='9e8948c6d487fb4a8c9e5016fb2db138a6a847eddcd843a578d51c1643fa23aa':raise SystemExit('Referência divergente')
def prepare():
    if A.exists():raise SystemExit('Diretório já existe; não sobrescrever')
    roots=[]
    for r in sorted((B/'runs').iterdir()):
        if not re.fullmatch(r'REP-\d{3}-[12]',r.name):continue
        cp=read(r/'checkpoint.json'); manifest=read(r/'SHA256.json')
        for f,h in manifest.items():
            t=r/f
            if not t.resolve().is_relative_to(r.resolve()) or t.is_symlink() or sha(t)!=h:raise SystemExit('Hash de sessão divergente '+r.name+'/'+f)
        roots.append((r,cp))
    if Counter(cp['state'] for _,cp in roots)!=Counter(finished=79,failed=1):raise SystemExit('Contagem de sessões inesperada')
    A.mkdir();C.mkdir(); mapping={}; inventory={}
    for r,cp in roots:
        if cp['state']!='finished':continue
        cid='C-'+secrets.token_hex(8); mapping[cid]=r.name; case=C/cid; inp=case/'input';(inp/'shared').mkdir(parents=True);(case/'out').mkdir()
        missing=[]
        for f in ['solve.py','model.json','formulacao.md','evidence.json']:
            s=r/'work'/f
            if s.is_file() and not s.is_symlink():shutil.copyfile(s,inp/f)
            else:missing.append(f)
        shutil.copyfile(B/'N2.json',inp/'shared/problema_p2_public.json')
        inventory[cid]={'missing':missing,'changed_inputs':cp.get('changed_inputs',[]),'files':{str(p.relative_to(inp)):sha(p) for p in inp.rglob('*') if p.is_file()}}
    write(M,mapping);M.chmod(0o600);write(A/'inventario.json',inventory)
    print('79 candidatos preparados; nenhum mapa A/B consultado.')
def classify(p,o,e,s,ref):
    try:
        if s.get('returncode')!=0 or o.get('status')!='optimal':raise ValueError('execution/status not optimal')
        primary=check(p,o,e)
        historical=check(p,o,e,qtol=1e-5,rtol=1e-3,vtol=1.0)
        if historical['status']=='NO_VIOLATION_AT_REPORTED_POINT':
            delta=expected(p,o['requested'])['FOPT']-ref
            historical['delta_FOPT_vs_reference']=delta
            historical['status']='OBJECTIVE_RESULT_DIVERGENCE' if abs(delta)>1 else 'CONSISTENT_AT_REPORTED_POINT'
        return primary,historical
    except (ValueError,KeyError,TypeError,OverflowError) as err:
        x={'status':'INSUFFICIENT','incomplete':[str(err)]};return x,x.copy()
def run():
    inv=read(A/'inventario.json'); image_id=subprocess.check_output(['docker','image','inspect',IMAGE,'--format','{{.Id}}'],text=True).strip()
    if not image_id.startswith('sha256:2ed4e0527102'):raise SystemExit('Imagem diferente da informada')
    env={'image_id':image_id,'docker':subprocess.check_output(['docker','--version'],text=True).strip(),'host_python':sys.version,'controller_sha256':sha(Path(__file__))}
    ep=A/'ambiente.json'
    if ep.exists() and read(ep)!=env:raise SystemExit('Ambiente mudou; não retomar automaticamente')
    write(ep,env)
    for i,(cid,rec) in enumerate(sorted(inv.items()),1):
        case=C/cid; inp=case/'input';out=case/'out';done=case/'done.json'
        for f,h in rec['files'].items():
            if sha(inp/f)!=h:raise SystemExit('Entrada alterada '+cid)
        if done.exists():continue
        if any(out.iterdir()):raise SystemExit('Saída parcial sem checkpoint; preservar e investigar '+cid)
        if rec['missing'] or rec['changed_inputs']:
            write(done,{'skipped':'missing artifact or changed inputs'});continue
        name='n2eval-'+cid.lower()
        cmd=['docker','run','--rm','--name',name,'--network','none','--read-only','--cap-drop','ALL','--security-opt','no-new-privileges','--pids-limit','64','--memory','1500m','--cpus','1','--user',f'{os.getuid()}:{os.getgid()}','--tmpfs','/tmp:rw,noexec,nosuid,size=64m','-e','OPENBLAS_NUM_THREADS=1','-e','OMP_NUM_THREADS=1','-e','MKL_NUM_THREADS=1','-e','PYTHONDONTWRITEBYTECODE=1','--mount',f'type=bind,src={inp},dst=/candidate,readonly','--mount',f'type=bind,src={out},dst=/out','--mount',f'type=bind,src={B/"worker.py"},dst=/worker.py,readonly','--entrypoint','python3',image_id,'/worker.py']
        print(f'{i}/79 START {cid}',flush=True)
        with (case/'docker.log').open('wb') as log:
            try:rc=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,timeout=75).returncode
            except subprocess.TimeoutExpired:
                subprocess.run(['docker','rm','-f',name],stdout=log,stderr=subprocess.STDOUT);rc=124
        write(done,{'returncode':rc});print(f'{i}/79 END {cid} rc={rc}',flush=True)
        if rc!=0:raise SystemExit('Falha do ambiente; investigar antes de continuar')
def analyze():
    inv=read(A/'inventario.json');p=read(B/'N2.json');ref=read(B/'private/reference.json')['policies']; rows=[]; summaries=[]
    for cid in sorted(inv):
        case=C/cid;done=read(case/'done.json'); rs=[]
        for e in p['optimization']['epsilon_candidates']:
            pol=e['policy'];eps=e['epsilon_FWIT'];out=case/'out';row={'candidate':cid,'policy':pol,'epsilon':eps}
            try:
                if done.get('returncode')!=0:raise ValueError('worker unavailable')
                s=read(out/(pol+'.status'));o=read(out/(pol+'.json'));a,b=classify(p,o,eps,s,ref[pol]['FOPT']);row['output_sha256']=sha(out/(pol+'.json'))
            except (OSError,ValueError,TypeError,KeyError) as err:a=b={'status':'INSUFFICIENT','incomplete':[str(err)]}
            row.update(primary=a,historical=b);rs.append(row);rows.append(row)
        def aggregate(key,success):
            ss=[r[key]['status'] for r in rs]
            return 'POINT_VIOLATION' if 'VIOLATION_AT_REPORTED_POINT' in ss else 'OBJECTIVE_RESULT_DIVERGENCE' if 'OBJECTIVE_RESULT_DIVERGENCE' in ss else 'FIVE_POINTS_CONSISTENT' if all(s==success for s in ss) else 'INSUFFICIENT'
        summaries.append({'candidate':cid,'primary':aggregate('primary','NO_VIOLATION_AT_REPORTED_POINT'),'historical':aggregate('historical','CONSISTENT_AT_REPORTED_POINT')})
    assert len(rows)==395 and len(summaries)==79
    for n in ['resultados_politicas.json','resultados_candidatos.json','FREEZE_RESULTS.sha256']:
        if (A/n).exists():raise SystemExit('Resultados já congelados; não sobrescrever')
    write(A/'resultados_politicas.json',rows);write(A/'resultados_candidatos.json',summaries)
    files=['inventario.json','ambiente.json','resultados_politicas.json','resultados_candidatos.json','mapa_restrito.json']
    (A/'FREEZE_RESULTS.sha256').write_text(''.join(f'{sha(A/f)}  {f}\n' for f in files))
    print('395 políticas; 79 candidatos; resultados congelados. Não abrir mapa ainda.')
    for k in ['primary','historical']:print(k,dict(Counter(r[k] for r in summaries)))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('action',choices=['prepare','run','analyze']);args=ap.parse_args();verify();{'prepare':prepare,'run':run,'analyze':analyze}[args.action]()
