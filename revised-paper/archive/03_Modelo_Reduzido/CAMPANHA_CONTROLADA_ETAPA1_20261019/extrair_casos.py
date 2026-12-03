"""Extrai apenas sumários existentes desta Etapa1. Não chama Flow nem altera fontes."""
from pathlib import Path
import csv,json,re,hashlib,argparse
import numpy as np
from opm.io.ecl import ESmry
BASE=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('--partial',action='store_true');args=p.parse_args()
manifest=list(csv.DictReader((BASE/'matriz_13_casos.csv').open()))
cases=[];wells=[];series=[];field_series=[];errors=[];sources=[]
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def write(name,rows):
 if not rows:return
 with (BASE/name).open('w',newline='') as f:
  keys=list(dict.fromkeys(k for row in rows for k in row))
  w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
for row in manifest:
 cid=row['id'];folder=BASE/'casos'/cid;status_path=folder/'run_status.json'
 r={'id':cid,'case_id':cid,'status':'pendente','exit_code':'','return_code':'','T_dias':'','T_final_dias':'','FOPT_final':'','FWIT_final':'','FWPT_final':'','duration_s':'','simulation_time_s':'','fonte_summary':str(folder/'EGG_MODEL_ECL.SMSPEC'),'fonte_log':str(folder/'logs/flow.stdout')}
 for i in range(1,9):r[f'INJECT{i}_rate']=r[f'q{i}_solicitada']=float(row[f'q{i}'])
 if not status_path.exists():cases.append(r);continue
 status=json.loads(status_path.read_text());r.update(exit_code=status.get('exit_code',''),return_code=status.get('exit_code',''),duration_s=status.get('duration_seconds',''),cpus=status.get('cpus'),omp_threads=status.get('omp_threads'),nice=status.get('nice'),execution_start=status.get('start'),execution_end=status.get('end'))
 if status.get('exit_code')!=0 or not status.get('complete_outputs'):
  r['status']='falhou' if 'exit_code' in status else 'em_execucao';cases.append(r);continue
 try:
  s=ESmry(str(folder/'EGG_MODEL_ECL.SMSPEC'));t=np.asarray(s['TIME'],float);dt=np.diff(np.r_[0,t])
  assert len(t) and np.all(np.diff(t)>0) and abs(t[-1]-3600)<1e-6
  fopt=np.asarray(s['FOPT'],float);fwit=np.asarray(s['FWIT'],float);fwpt=np.asarray(s['FWPT'],float)
  r.update(status='ok',T_dias=float(t[-1]),T_final_dias=float(t[-1]),FOPT_final=float(fopt[-1]),FWIT_final=float(fwit[-1]),FWPT_final=float(fwpt[-1]),report_steps=len(t))
  text=(folder/'logs/flow.stdout').read_text(errors='replace')
  match=re.search(r'Simulation time\s*:\s*([\d.]+)',text)
  if match:r['simulation_time_s']=float(match[1])
  version=re.search(r'Flow\s+(?:version\s*)?([0-9]+\.[0-9]+[^\s]*)',text,re.I)
  r['flow_version_header']=version[1] if version else 'ver_cabecalho_stdout'
  for k,tm in enumerate(t):field_series.append(dict(id=cid,T_dias=float(tm),FOPT=float(fopt[k]),FWIT=float(fwit[k]),FWPT=float(fwpt[k])))
  max_all=0
  for i in range(1,9):
   name=f'INJECT{i}';q=np.asarray(s[f'WWIR:{name}'],float);b=np.asarray(s[f'WBHP:{name}'],float);requested=float(row[f'q{i}']);deficit=np.maximum(requested-q,0)
   assert len(q)==len(b)==len(t) and np.all(np.isfinite(q)) and np.all(np.isfinite(b))
   duration_near=float(dt@(b>=419.9));duration420=float(dt@(b>=420));max_all=max(max_all,float(b.max()))
   w=dict(id=cid,poco=name,q_solicitada=requested,q_real_final=float(q[-1]),q_real_min=float(q.min()),q_real_max=float(q.max()),q_real_media_amostral=float(q.mean()),q_real_media_temporal_aprox=float(dt@q/t[-1]),WBHPmax=float(b.max()),WBHP_final=float(b[-1]),tempo_ge419_9_dias=duration_near,fracao_ge419_9=duration_near/float(t[-1]),tempo_ge420_dias=duration420,fracao_ge420=duration420/float(t[-1]),deficit_volume_m3=float(dt@deficit),deficit_max_m3_d=float(deficit.max()),amostras_deficit=int(np.sum(deficit>1e-6)),amostras_ge419_9=int(np.sum(b>=419.9)),amostras_ge420=int(np.sum(b>=420)),fonte=str(folder/'EGG_MODEL_ECL.SMSPEC'),metodo_tempo='intervalo anterior classificado pelo endpoint direito; aproximacao em report_steps')
   wells.append(w);r[f'q{i}_real_final']=float(q[-1]);r[f'q{i}_real_media_temporal_aprox']=w['q_real_media_temporal_aprox']
   for k,tm in enumerate(t):series.append(dict(id=cid,poco=name,T_dias=float(tm),intervalo_dias=float(dt[k]),WWIR=float(q[k]),WBHP=float(b[k]),q_solicitada=requested))
  r['WBHP_max_todos_injetores']=max_all
  for name in ['EGG_MODEL_ECL.DATA','ACTIVE.INC','mDARCY.INC','SCHEDULE_NEW.INC','EGG_MODEL_ECL.SMSPEC','EGG_MODEL_ECL.UNSMRY','EGG_MODEL_ECL.ESMRY','run_status.json','logs/flow.stdout','logs/flow.stderr','monitor_opm.log']:
   file=folder/name;sources.append(dict(id=cid,arquivo=str(file),bytes=file.stat().st_size,sha256=sha(file)))
 except Exception as e:
  r['status']='erro_extracao';r['erro']=repr(e);errors.append(dict(id=cid,erro=repr(e)))
 cases.append(r)
write('resultados_casos.csv',cases);write('resultados_pocos.csv',wells);write('series_pocos.csv',series);write('series_campo.csv',field_series);write('fontes_sha256.csv',sources)
summary={'casos_planejados':13,'casos_ok':sum(r['status']=='ok' for r in cases),'status':{r['id']:r['status'] for r in cases},'registros_pocos':len(wells),'registros_series_pocos':len(series),'errors':errors,'volumes':'FOPT FWIT FWPT nativos m3 METRIC','vazoes':'m3/d','pressao':'bar; maximo de amostras reportadas, nao maximo continuo','tempo_proximidade':'aproximacao degrau endpoint direito em intervalos de reporte; fracoes temporais distintas das amostrais','deficit_volume':'integracao aproximada WWIR reportado, nao WWIT nativo; FWIT campo e cumulativo nativo'}
(BASE/'verificacao_extracao.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2));print(json.dumps(summary,ensure_ascii=False))
if not args.partial:assert summary['casos_ok']==13 and len(wells)==104 and not errors
