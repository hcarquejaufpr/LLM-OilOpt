#!/usr/bin/env python3
"""Select and freeze P2 FOPT/FWIT surrogates using calibration data only.

Uses:
- 13 Stage-1 calibration cases (C001-C013)
- 27 Stage-2 calibration/adaptive cases (C014-C036, A1-A4)
- 12 P2-E1 OFAT cases

Never reads Stage-2 held-out C037-C044 as training and never reads/runs P2-E2.
"""
import csv, hashlib, json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
S1=ROOT/'03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA1_20261019/resultados_casos.csv'
S2=ROOT/'03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/resultados_casos.csv'
E1=HERE/'P2_E1_RESULTADOS.csv'
OUT_CV=HERE/'P2_SURROGATES_CV.csv'
OUT_FREEZE=HERE/'P2_SURROGATES_CONGELADOS.json'
OUT_REPORT=HERE/'P2_SURROGATES_RELATORIO.md'

QCOLS=(2,3,4,5,6,7,8)
OLD_PWL=(3,6,7,8)
NEW=(2,4,5)
FAMILIES=('linear_7d','quadratico_7d','hibrido_L_PWL79','hibrido_Q_PWL79')

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def readcsv(p): return list(csv.DictReader(p.open()))
def metrics(y,p):
    y=np.asarray(y,float);p=np.asarray(p,float);e=p-y
    den=np.sum((y-y.mean())**2)
    return {'MAE':float(np.mean(np.abs(e))),'RMSE':float(np.sqrt(np.mean(e*e))),
            'max_abs':float(np.max(np.abs(e))),'MAPE_pct':float(100*np.mean(np.abs(e)/np.maximum(np.abs(y),1e-12))),
            'R2':float(1-np.sum(e*e)/den) if den>0 else None}

def features(q,family):
    q=np.asarray(q,float); z=(q-70.0)/20.0
    cols=[np.ones(len(q))]+[z[:,j] for j in range(7)]
    if family=='quadratico_7d': cols += [z[:,j]**2 for j in range(7)]
    elif family=='hibrido_L_PWL79':
        idx=[QCOLS.index(i) for i in OLD_PWL]
        cols += [np.maximum(0,(q[:,j]-79.5)/20.0) for j in idx]
    elif family=='hibrido_Q_PWL79':
        idx_new=[QCOLS.index(i) for i in NEW]; idx_old=[QCOLS.index(i) for i in OLD_PWL]
        cols += [z[:,j]**2 for j in idx_new]
        cols += [np.maximum(0,(q[:,j]-79.5)/20.0) for j in idx_old]
    elif family!='linear_7d': raise ValueError(family)
    return np.column_stack(cols)

def feature_names(family):
    names=['intercept']+[f'z_q{i}' for i in QCOLS]
    if family=='quadratico_7d': names += [f'z2_q{i}' for i in QCOLS]
    elif family=='hibrido_L_PWL79': names += [f'hinge79_q{i}' for i in OLD_PWL]
    elif family=='hibrido_Q_PWL79': names += [f'z2_q{i}' for i in NEW]+[f'hinge79_q{i}' for i in OLD_PWL]
    return names

def assemble():
    data=[]
    s1=readcsv(S1); assert len(s1)==13
    for r in s1:
        assert r['status']=='ok' and abs(float(r['T_final_dias'])-3600)<1e-6
        q={i:79.5 for i in QCOLS}
        for i in OLD_PWL: q[i]=float(r[f'q{i}_solicitada'])
        data.append({'id':r['id'],'source':'stage1',**{f'q{i}':q[i] for i in QCOLS},'FOPT':float(r['FOPT_final']),'FWIT':float(r['FWIT_final'])})
    s2=readcsv(S2)
    train2=[r for r in s2 if r['role'] in ('CALIBRACAO','ADAPTATIVO')]
    assert len(train2)==27
    assert not any(r['case_id'] in {f'C{i:03d}' for i in range(37,45)} for r in train2)
    for r in train2:
        assert r['operational_status']=='complete' and abs(float(r['T_days'])-3600)<1e-6
        q={i:79.5 for i in QCOLS}
        for i in OLD_PWL: q[i]=float(r[f'q{i}_requested'])
        data.append({'id':r['case_id'],'source':'stage2',**{f'q{i}':q[i] for i in QCOLS},'FOPT':float(r['FOPT_final']),'FWIT':float(r['FWIT_final'])})
    e1=readcsv(E1); assert len(e1)==12
    for r in e1:
        q={i:79.5 for i in QCOLS}; changed=int(r['changed_well'].replace('INJECT','')); assert changed in NEW
        q[changed]=float(r['changed_rate'])
        data.append({'id':r['case_id'],'source':'p2_e1',**{f'q{i}':q[i] for i in QCOLS},'FOPT':float(r['FOPT_final']),'FWIT':float(r['FWIT_final'])})
    assert len(data)==52 and len({r['id'] for r in data})==52
    return data

def assess(q,y,family):
    X=features(q,family); p=X.shape[1]; rank=int(np.linalg.matrix_rank(X))
    beta=np.linalg.lstsq(X,y,rcond=None)[0]; pred=X@beta
    loo=[]; coefs=[]; fail=[]
    for j in range(len(y)):
        Xi=np.delete(X,j,axis=0); yi=np.delete(y,j)
        if np.linalg.matrix_rank(Xi)<p: fail.append(j); continue
        b=np.linalg.lstsq(Xi,yi,rcond=None)[0]; loo.append((j,float(X[j]@b))); coefs.append(b)
    lm=metrics(y[[j for j,_ in loo]],[v for _,v in loo]) if loo else {}
    drift=max(np.linalg.norm(b[1:]-beta[1:])/(np.linalg.norm(beta[1:])+1e-12) for b in coefs) if coefs else None
    return {'family':family,'parameters':p,'rank':rank,'condition_scaled':float(np.linalg.cond(X)),
            **{f'train_{k}':v for k,v in metrics(y,pred).items()},'LOO_n':len(loo),
            **{f'LOO_{k}':v for k,v in lm.items()},'LOO_rank_failures':';'.join(str(i) for i in fail),
            'max_relative_nonintercept_coefficient_change_LOO':float(drift) if drift is not None else None,
            'beta':beta.tolist(),'feature_names':feature_names(family)}

def choose(results,n):
    eligible=[r for r in results if r['rank']==r['parameters'] and r['LOO_n']==n]
    if not eligible: raise RuntimeError('No eligible family')
    best=min(r['LOO_RMSE'] for r in eligible)
    within=[r for r in eligible if r['LOO_RMSE']<=1.05*best]
    return min(within,key=lambda r:(r['parameters'],r['LOO_RMSE']))

def main():
    data=assemble(); q=np.array([[r[f'q{i}'] for i in QCOLS] for r in data],float)
    outputs={}; flat=[]
    for target in ('FOPT','FWIT'):
        y=np.array([r[target] for r in data],float)
        rs=[assess(q,y,f) for f in FAMILIES]; winner=choose(rs,len(data))
        outputs[target]={'selected_family':winner['family'],
                         'selection_rule':'full rank + 52/52 LOO; best LOO RMSE, but any family within 5% of best yields preference to fewer parameters; tie by lower RMSE',
                         'selected_coefficients':dict(zip(winner['feature_names'],winner['beta'])),
                         'selected_metrics':{k:v for k,v in winner.items() if k not in ('beta','feature_names')},
                         'all_candidates':[{k:v for k,v in r.items() if k not in ('beta','feature_names')} for r in rs]}
        for r in rs: flat.append({'target':target,**{k:v for k,v in r.items() if k not in ('beta','feature_names')}})
    with OUT_CV.open('w',newline='') as f:
        fields=list(flat[0]); w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(flat)
    freeze={'status':'FROZEN_BEFORE_P2_E2','training_n':52,'training_ids':[r['id'] for r in data],
            'sources':{'stage1':sha(S1),'stage2':sha(S2),'p2_e1':sha(E1)},
            'excluded_stage2_reserved_ids':[f'C{i:03d}' for i in range(37,45)],
            'p2_e2_read_or_used':False,'q_order':list(QCOLS),
            'scaling':'z=(q-70)/20; old-well hinge=max(0,(q-79.5)/20)',
            'families':list(FAMILIES),'responses':outputs}
    if OUT_FREEZE.exists():
        old=json.loads(OUT_FREEZE.read_text())
        if old!=freeze: raise RuntimeError('Existing freeze differs; refusing overwrite')
    else: OUT_FREEZE.write_text(json.dumps(freeze,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
    report=['# Seleção dos surrogates P2 — calibração antes do E2','',
            '**Treino:** 52 casos (13 Etapa 1 + 27 Etapa 2 calibração/adaptativos + 12 P2-E1).',
            'C037–C044 e P2-E2 não participam desta seleção.','',
            '|Resposta|Família|p|rank|RMSE LOO|MAE LOO|máx. abs. LOO|R² LOO|drift coef.|',
            '|---|---|---:|---:|---:|---:|---:|---:|---:|']
    for target in ('FOPT','FWIT'):
        for r in outputs[target]['all_candidates']:
            mark=' **← selecionado**' if r['family']==outputs[target]['selected_family'] else ''
            report.append(f"|{target}|{r['family']}{mark}|{r['parameters']}|{r['rank']}|{r['LOO_RMSE']:.3f}|{r['LOO_MAE']:.3f}|{r['LOO_max_abs']:.3f}|{r['LOO_R2']:.5f}|{r['max_relative_nonintercept_coefficient_change_LOO']:.4f}|")
    report += ['','Seleção congelada em P2_SURROGATES_CONGELADOS.json antes de qualquer execução/leitura de P2-E2.',
               'Este script não resolve o MILP P2 e não executa OPM.']
    OUT_REPORT.write_text('\n'.join(report)+'\n')
    print(json.dumps({t:{'selected':outputs[t]['selected_family'],'LOO_RMSE':outputs[t]['selected_metrics']['LOO_RMSE'],'LOO_MAE':outputs[t]['selected_metrics']['LOO_MAE']} for t in ('FOPT','FWIT')},indent=2))

if __name__=='__main__': main()
