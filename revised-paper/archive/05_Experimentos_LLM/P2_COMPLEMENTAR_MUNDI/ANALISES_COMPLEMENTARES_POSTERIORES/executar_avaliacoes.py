import os,json,subprocess,concurrent.futures
from pathlib import Path
D=Path(__file__).resolve().parent;B=D.parent;O=B.parent/'P2_V3_20261023';jobs=[]
for p in sorted((B/'pacote_cego').glob('C*')):
 if not (D/'original_em_N1_N2'/f'{p.name}.json').exists():jobs.append(('avaliar_historico.py',p.name))
for p in sorted((O/'PACOTE_CEGO_P2_V3').glob('P2V3-C*')):
 if not (D/'rigoroso_em_N0_validado'/f'{p.name}.json').exists():jobs.append(('rigoroso_em_N0.py',p.name))
def run(job):
 script,cid=job;env=dict(os.environ);env['P2_CANDIDATE']=cid;log=D/'logs'/f'{script}_{cid}.log';log.parent.mkdir(exist_ok=True)
 with log.open('a') as f:r=subprocess.run(['python3',str(D/script)],stdout=f,stderr=f,env=env)
 print(script,cid,'exit',r.returncode,flush=True);return {'script':script,'candidate_id':cid,'exit_code':r.returncode}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:results=list(pool.map(run,jobs))
(D/'execution_results.json').write_text(json.dumps(results,indent=2)+'\n')
subprocess.run(['python3',str(D/'consolidar_cegado.py')],check=True)
