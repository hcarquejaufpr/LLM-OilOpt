"""Somente leitura de tabelas existentes; filtra IDs refit-51 antes de usar medidas."""
from pathlib import Path
import csv,json
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(__file__).resolve().parent
BASE=ROOT/'03_Modelo_Reduzido/P2_ARTIGO_20261022'
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
cal=read(BASE/'P2_CAMADA1_DATASET.csv'); ids={r['case_id'] for r in cal}
rows=[]
for p,fields in [(ROOT/'03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/REQUESTED_VS_REALIZED.csv',('requested_m3_d','realized_mean_m3_d','WBHP_max_bar','time_ge419_9_days_approx')),(BASE/'P2_E1_REQUESTED_VS_REALIZED.csv',('requested','realized_mean','WBHP_max','time_ge419_9_days')),(BASE/'P2_E3_REQUESTED_VS_REALIZED.csv',('requested','realized_mean','WBHP_max','time_ge419_9_days'))]:
    for r in read(p):
        if r['case_id'] not in ids:continue
        q,real,bhp,days=[float(r[k]) for k in fields]
        rows.append(dict(group='calibracao51',policy=r['case_id'],well=r['well'],q=q,r=real,deficit=q-real,WBHP_max=bhp,days_ge419_9=days))
assert len(rows)==408 and len({(r['policy'],r['well']) for r in rows})==408
for c in cal:
    for i in range(1,9):
        rr=next(r for r in rows if r['policy']==c['case_id'] and r['well']==f'INJECT{i}')
        assert abs(rr['r']-float(c[f'INJECT{i}_real']))<1e-10
for rr in read(BASE/'VALIDACAO_FISICA_POS_OTIMIZACAO_P2_V3_20261025/TABELA_VAZOES.csv'):
    q,r=float(rr['q_requested']),float(rr['r_OPM_mean'])
    rows.append(dict(group='N0_N1',policy=rr['policy'],well=rr['well'],q=q,r=r,deficit=q-r,WBHP_max=float(rr['WBHP_max']),days_ge419_9=None))
n2=ROOT/'05_Experimentos_LLM/P2_COMPLEMENTAR_MUNDI/validacao_fisica_n2'
for policy,rr in json.loads((n2/'resultados.json').read_text()).items():
    src=n2/'casos'/policy/'POLITICA_P2_V3.json'
    if not src.exists():
        # P1/P2 reused: original frozen policy in physical validation
        src=BASE/'VALIDACAO_FISICA_POS_OTIMIZACAO_P2_V3_20261025/casos'/policy/'POLITICA_P2_V3.json'
    data=json.loads(src.read_text())
    for well,wr in rr['physical']['wells'].items():
        q=float(data['requested_q_sm3_day'][int(well.removeprefix('INJECT'))-1]); real=float(wr['WWIR_time_weighted_mean_sm3_day'])
        rows.append(dict(group='N2',policy=policy,well=well,q=q,r=real,deficit=q-real,WBHP_max=wr['WBHP_max_barsa'],days_ge419_9=None))
with (OUT/'DARCY_DADOS_FISICOS.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
result={}
for group in ['calibracao51','N0_N1','N2']:
    rs=[r for r in rows if r['group']==group]
    d=np.array([r['deficit'] for r in rs]); b=np.array([r['WBHP_max'] for r in rs]); hit=b>=419.9
    # Numerical threshold removes summary single-precision round-off (~10^-6 Sm3/d).
    pos=d>1e-4
    result[group]=dict(n=len(rs),positive_deficit=int(pos.sum()),negative_deficit_lt_minus1e4=int((d< -1e-4).sum()),hit419_9=int(hit.sum()),exact420=int((abs(b-420)<1e-6).sum()),positive_and_hit=int((pos&hit).sum()),positive_without_hit=int((pos&~hit).sum()),hit_without_positive=int((~pos&hit).sum()),neither=int((~pos&~hit).sum()),max_deficit=float(d.max()),min_deficit=float(d.min()),pearson_deficit_WBHPmax=float(np.corrcoef(d,b)[0,1]),wells={w:dict(positive=sum(r['deficit']>1e-4 for r in rs if r['well']==w),hit=sum(r['WBHP_max']>=419.9 for r in rs if r['well']==w)) for w in sorted({r['well'] for r in rs})})
    result[group]['by_policy']={p:dict(q=sum(r['q'] for r in rs if r['policy']==p),real=sum(r['r'] for r in rs if r['policy']==p),deficit=sum(r['deficit'] for r in rs if r['policy']==p),hit_wells=[r['well'] for r in rs if r['policy']==p and r['WBHP_max']>=419.9]) for p in sorted({r['policy'] for r in rs})}
(OUT/'DARCY_RESUMO.json').write_text(json.dumps(result,indent=2))
print(json.dumps({g:{k:v for k,v in r.items() if k not in ('wells','by_policy')} for g,r in result.items()},indent=2))
