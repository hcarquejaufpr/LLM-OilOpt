#!/usr/bin/env python3
"""Camada 2 P2: realized_mean -> FOPT/FWIT, with end-to-end evaluation.
Requires outputs from camada1_derating.py. E2 is never used for fitting.
"""
import csv,json,hashlib
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
D1=HERE/'P2_CAMADA1_DATASET.csv'
M1=HERE/'P2_CAMADA1_MODELOS.json'
S2R=ROOT/'03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/resultados_casos.csv'
E1R=HERE/'P2_E1_RESULTADOS.csv'
E3R=HERE/'P2_E3_RESULTADOS.csv'
OLD=HERE/'P2_SURROGATES_CONGELADOS.json'
OUT_CV=HERE/'P2_CAMADA2_CV.csv'
OUT_JSON=HERE/'P2_CAMADA2_MODELOS.json'
OUT_MD=HERE/'P2_CAMADA2_RELATORIO.md'

WELLS=[f'INJECT{i}' for i in range(1,9)]
FORBIDDEN={f'P2R{i:02d}' for i in range(1,9)} | {f'C{i:03d}' for i in range(37,45)}

def readcsv(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def response_map():
    out={}
    for r in readcsv(S2R):
        if r['role'] not in ('CALIBRACAO','ADAPTATIVO'): continue
        if r['case_id'] in FORBIDDEN: raise RuntimeError('reserved leaked')
        out[r['case_id']]={'FOPT':float(r['FOPT_final']),'FWIT':float(r['FWIT_final'])}
    assert len(out)==27
    for r in readcsv(E1R):
        out[r['case_id']]={'FOPT':float(r['FOPT_final']),'FWIT':float(r['FWIT_final'])}
    for r in readcsv(E3R):
        out[r['case_id']]={'FOPT':float(r['FOPT_final']),'FWIT':float(r['FWIT_final'])}
    assert len(out)==51
    return out

def dataset():
    resp=response_map(); rows=[]
    for r in readcsv(D1):
        d=dict(r)
        for k,v in list(d.items()):
            if k not in ('case_id','source','split'): d[k]=float(v)
        d.update(resp[d['case_id']]); rows.append(d)
    cal=[r for r in rows if r['split']=='calibration']
    dev=[r for r in rows if r['split']=='development_validation']
    assert len(cal)==39 and len(dev)==12
    return cal,dev,rows

def f_names(family):
    if family=='linear_8d': return ['intercept']+[f'r{i}' for i in range(1,9)]
    if family=='quadratic_additive_8d': return ['intercept']+[f'r{i}' for i in range(1,9)]+[f'r2_{i}' for i in range(1,9)]
    if family=='linear_8d_plus_total2': return ['intercept']+[f'r{i}' for i in range(1,9)]+['rtotal2']
    if family=='total_real_linear': return ['intercept','rtotal']
    if family=='total_real_quadratic': return ['intercept','rtotal','rtotal2']
    raise KeyError(family)

def features_from_real(real,family):
    vals={'intercept':1.0}
    for i in range(1,9):
        z=(real[f'INJECT{i}']-80.0)/20.0
        vals[f'r{i}']=z; vals[f'r2_{i}']=z*z
    rt=sum(real.values()); vals['rtotal']=(rt-600.0)/20.0; vals['rtotal2']=vals['rtotal']**2
    return [vals[n] for n in f_names(family)]

def actual_real(r): return {w:r[w+'_real'] for w in WELLS}

def fit(rows,family,target,real_provider=actual_real):
    X=np.asarray([features_from_real(real_provider(r),family) for r in rows],float)
    y=np.asarray([r[target] for r in rows],float)
    rank=int(np.linalg.matrix_rank(X))
    if rank!=X.shape[1]: raise ValueError(f'rank {rank}/{X.shape[1]}')
    b=np.linalg.lstsq(X,y,rcond=None)[0]
    return b,rank

def predict_real(real,family,b): return float(np.dot(features_from_real(real,family),b))
def metrics(rows,family,target,b,real_provider):
    e=np.asarray([predict_real(real_provider(r),family,b)-r[target] for r in rows],float)
    return {'n':len(e),'MAE':float(np.mean(np.abs(e))),'RMSE':float(np.sqrt(np.mean(e*e))),
            'max_abs':float(np.max(np.abs(e))),'bias':float(np.mean(e))}

def loo(rows,family,target):
    e=[];fails=0
    for i,r in enumerate(rows):
        tr=rows[:i]+rows[i+1:]
        try:
            b,_=fit(tr,family,target)
            e.append(predict_real(actual_real(r),family,b)-r[target])
        except Exception:fails+=1
    if not e:return {'n':0,'RMSE':None,'MAE':None,'max_abs':None,'bias':None,'failures':fails}
    a=np.asarray(e,float)
    return {'n':len(a),'RMSE':float(np.sqrt(np.mean(a*a))),'MAE':float(np.mean(np.abs(a))),
            'max_abs':float(np.max(np.abs(a))),'bias':float(np.mean(a)),'failures':fails}

def layer1_predictor():
    m=json.loads(M1.read_text())['models']
    def feat1(r,family,well):
        own=(r[well+'_req']-80.0)/20.0; Q=(r['Qtotal_req']-600.0)/20.0
        vals={'intercept':1.0,'own':own,'Q':Q,'own2':own*own,'Q2':Q*Q}
        for i in range(2,9):vals[f'q{i}']=(r[f'INJECT{i}_req']-80.0)/20.0
        return vals
    def provider(r):
        out={}
        for w in WELLS:
            mm=m[w]; fam=mm['family']; names=mm.get('calibration_feature_names',mm['feature_names']); co=mm.get('calibration_coefficients',mm['coefficients'])
            if fam=='zero': deficit=0.0
            else:
                vals=feat1(r,fam,w)
                deficit=sum(vals[n]*b for n,b in zip(names,co))
            deficit=max(0.0,min(r[w+'_req'],deficit))
            out[w]=r[w+'_req']-deficit
        return out
    return provider


def layer1_total_predictor():
    mm=json.loads(M1.read_text())['aggregate_model']
    fam=mm['family']; names=mm['feature_names']; co=mm.get('calibration_coefficients',mm['coefficients'])
    def provider(r):
        Q=(r['Qtotal_req']-600.0)/20.0
        vals={'intercept':1.0,'Q':Q,'Q2':Q*Q}
        for i in range(2,9): vals[f'q{i}']=(r[f'INJECT{i}_req']-80.0)/20.0
        return sum(vals[n]*b for n,b in zip(names,co))
    return provider

def total_as_real_dict(qtotal):
    return {'INJECT1':qtotal,**{f'INJECT{i}':0.0 for i in range(2,9)}}

def old_direct_predict(r,target):
    old=json.loads(OLD.read_text())['responses'][target]['selected_coefficients']
    z={i:(r[f'INJECT{i}_req']-70.0)/20.0 for i in range(2,9)}
    y=old['intercept']
    for i in range(2,9): y+=old[f'z_q{i}']*z[i]+old[f'z2_q{i}']*z[i]*z[i]
    return y

def direct_metrics(rows,target):
    e=np.asarray([old_direct_predict(r,target)-r[target] for r in rows],float)
    return {'MAE':float(np.mean(np.abs(e))),'RMSE':float(np.sqrt(np.mean(e*e))),
            'max_abs':float(np.max(np.abs(e))),'bias':float(np.mean(e))}

def choose(cands):
    eligible=[x for x in cands if x['eligible']]
    best=min(x['E3_oracle_RMSE'] for x in eligible)
    near=[x for x in eligible if x['E3_oracle_RMSE']<=best*1.05+1e-12]
    near.sort(key=lambda x:(x['parameters'],x['E3_oracle_RMSE'],x['LOO_RMSE']))
    return near[0]

def main():
    cal,dev,allr=dataset(); l1=layer1_predictor(); l1total=layer1_total_predictor()
    cvrows=[]; selected={}
    for target in ('FOPT','FWIT'):
        families=(['linear_8d','linear_8d_plus_total2','quadratic_additive_8d'] if target=='FOPT'
                  else ['total_real_linear','total_real_quadratic','linear_8d'])
        cands=[]
        for fam in families:
            try:
                b,rank=fit(cal,fam,target); cv=loo(cal,fam,target)
                oracle=metrics(dev,fam,target,b,actual_real)
                if fam.startswith('total_real_'):
                    total_provider=lambda r: total_as_real_dict(l1total(r))
                    e2e=metrics(dev,fam,target,b,total_provider)
                else:
                    e2e=metrics(dev,fam,target,b,l1)
                row={'target':target,'family':fam,'parameters':len(f_names(fam)),'rank':rank,
                     'eligible':cv['failures']==0 and cv['n']==39,
                     'LOO_RMSE':cv['RMSE'],'LOO_MAE':cv['MAE'],
                     'E3_oracle_RMSE':oracle['RMSE'],'E3_oracle_MAE':oracle['MAE'],
                     'E3_e2e_RMSE':e2e['RMSE'],'E3_e2e_MAE':e2e['MAE']}
            except Exception as ex:
                row={'target':target,'family':fam,'parameters':len(f_names(fam)),'rank':None,'eligible':False,
                     'LOO_RMSE':None,'LOO_MAE':None,'E3_oracle_RMSE':None,'E3_oracle_MAE':None,
                     'E3_e2e_RMSE':None,'E3_e2e_MAE':None,'error':repr(ex)}
            cands.append(row);cvrows.append(row)
        win=choose(cands)
        b,rank=fit(allr,win['family'],target)
        selected[target]={'family':win['family'],'feature_names':f_names(win['family']),
                          'coefficients':[float(x) for x in b],'refit_n':51,
                          'calibration_LOO_RMSE':win['LOO_RMSE'],
                          'development_E3_oracle_RMSE':win['E3_oracle_RMSE'],
                          'development_E3_e2e_RMSE':win['E3_e2e_RMSE'],
                          'refit_oracle_metrics':metrics(allr,win['family'],target,b,actual_real)}

    with OUT_CV.open('w',newline='') as f:
        fields=['target','family','parameters','rank','eligible','LOO_RMSE','LOO_MAE',
                'E3_oracle_RMSE','E3_oracle_MAE','E3_e2e_RMSE','E3_e2e_MAE']
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(cvrows)

    baseline={t:direct_metrics(dev,t) for t in ('FOPT','FWIT')}
    out={'status':'CAMADA2_DEVELOPMENT_SELECTED_NOT_E4_VALIDATED',
         'p2_e2_used':False,'calibration_n':39,'development_validation_n':12,'refit_n':51,
         'sources':{'layer1_dataset':sha(D1),'layer1_models':sha(M1),'stage2_results':sha(S2R),
                    'e1_results':sha(E1R),'e3_results':sha(E3R),'old_direct_surrogate':sha(OLD)},
         'selection_rule':'lowest E3 oracle RMSE; within 5% prefer fewer parameters; FWIT may use direct Qtotal_realized prediction from Layer 1; end-to-end E3 reported separately',
         'models':selected,'old_direct_requested_baseline_on_E3':baseline,
         'next_required_step':'Assess improvement, freeze full two-layer architecture, then create untouched P2-E4.'}
    OUT_JSON.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')

    md=['# P2 Camada 2 — realized_mean → FOPT/FWIT','',
        '**Status:** desenvolvimento; E2 não usado no ajuste. E3 é validação de desenvolvimento sem refit da Camada 1.','',
        '|Resposta|Família|RMSE LOO calib.|RMSE E3 oracle|RMSE E3 end-to-end|RMSE surrogate direto antigo E3|',
        '|---|---|---:|---:|---:|---:|']
    for t in ('FOPT','FWIT'):
        m=selected[t]
        md.append(f"|{t}|{m['family']}|{m['calibration_LOO_RMSE']:.3f}|{m['development_E3_oracle_RMSE']:.3f}|{m['development_E3_e2e_RMSE']:.3f}|{baseline[t]['RMSE']:.3f}|")
    md += ['', '## Leitura',
           '- **Oracle:** usa realized_mean observado no OPM para testar se a representação física resolve o erro.',
           '- **End-to-end:** usa realized_mean previsto pela Camada 1; é a métrica relevante para o futuro otimizador.',
           '- **Baseline direto:** surrogate quadrático anterior usando somente requested.',
           '', '## Próximo passo',
           'Se o fluxo end-to-end melhorar materialmente o baseline direto, congelar a arquitetura em duas camadas e desenhar P2-E4 reservado.',
           '']
    OUT_MD.write_text('\n'.join(md))
    print(json.dumps({'status':out['status'],
                      'selected':{t:selected[t]['family'] for t in selected},
                      'baseline_E3':baseline,
                      'end_to_end_E3':{t:selected[t]['development_E3_e2e_RMSE'] for t in selected}},
                     indent=2,ensure_ascii=False))

if __name__=='__main__': main()
