#!/usr/bin/env python3
"""Camada 1 P2: requested -> realized_mean. E2 is never used.
Development design:
- calibration: 27 Stage2 CALIBRACAO/ADAPTATIVO + 12 P2-E1 = 39 cases
- development validation: 12 P2-E3 cases
- after family selection, refit selected family on all 51 development cases
- P2-E4 remains future reserved test
"""
import csv,json,hashlib,math
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
S2=ROOT/'03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/REQUESTED_VS_REALIZED.csv'
E1=HERE/'P2_E1_REQUESTED_VS_REALIZED.csv'
E3=HERE/'P2_E3_REQUESTED_VS_REALIZED.csv'
OUT_DATA=HERE/'P2_CAMADA1_DATASET.csv'
OUT_CV=HERE/'P2_CAMADA1_CV.csv'
OUT_JSON=HERE/'P2_CAMADA1_MODELOS.json'
OUT_MD=HERE/'P2_CAMADA1_RELATORIO.md'

WELLS=[f'INJECT{i}' for i in range(1,9)]
AFFECTED={'INJECT1','INJECT3','INJECT6','INJECT7','INJECT8'}
FORBIDDEN={f'P2R{i:02d}' for i in range(1,9)} | {f'C{i:03d}' for i in range(37,45)}

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def readcsv(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))

def group_stage2():
    rows=readcsv(S2); out={}
    for r in rows:
        cid=r['case_id']
        if r['role'] not in ('CALIBRACAO','ADAPTATIVO'): continue
        if cid in FORBIDDEN: raise RuntimeError('reserved leaked: '+cid)
        d=out.setdefault(cid,{'case_id':cid,'source':'stage2','split':'calibration'})
        w=r['well']; d[w+'_req']=float(r['requested_m3_d']); d[w+'_real']=float(r['realized_mean_m3_d'])
    assert len(out)==27, len(out)
    return list(out.values())

def group_generic(path,source,split):
    rows=readcsv(path); out={}
    for r in rows:
        cid=r['case_id']
        if cid in FORBIDDEN: raise RuntimeError('reserved leaked: '+cid)
        d=out.setdefault(cid,{'case_id':cid,'source':source,'split':split})
        w=r['well']; d[w+'_req']=float(r['requested']); d[w+'_real']=float(r['realized_mean'])
    return list(out.values())

def dataset():
    cal=group_stage2()+group_generic(E1,'p2_e1','calibration')
    dev=group_generic(E3,'p2_e3','development_validation')
    assert len(cal)==39 and len(dev)==12
    allr=cal+dev
    assert len({r['case_id'] for r in allr})==51
    for r in allr:
        for w in WELLS:
            if w+'_req' not in r or w+'_real' not in r: raise RuntimeError(f'missing {r["case_id"]} {w}')
            r[w+'_deficit']=max(0.0,r[w+'_req']-r[w+'_real'])
        r['Qtotal_req']=sum(r[w+'_req'] for w in WELLS)
        r['Qtotal_real']=sum(r[w+'_real'] for w in WELLS)
        r['Qtotal_deficit']=r['Qtotal_req']-r['Qtotal_real']
    return cal,dev,allr

def feature_names(family,well):
    if family=='zero': return []
    if family=='total_linear': return ['intercept','Q']
    if family=='own_total_linear':
        return ['intercept','own','Q'] if well!='INJECT1' else ['intercept','Q']
    if family=='own_total_quadratic':
        return ['intercept','own','Q','own2','Q2'] if well!='INJECT1' else ['intercept','Q','Q2']
    if family=='all_requested_linear':
        # q1 is constant in the current P2 design, so exclude it to preserve rank.
        return ['intercept']+[f'q{i}' for i in range(2,9)]
    raise KeyError(family)

def feat(r,family,well):
    names=feature_names(family,well)
    own=(r[well+'_req']-80.0)/20.0
    Q=(r['Qtotal_req']-600.0)/20.0
    vals={'intercept':1.0,'own':own,'Q':Q,'own2':own*own,'Q2':Q*Q}
    for i in range(2,9): vals[f'q{i}']=(r[f'INJECT{i}_req']-80.0)/20.0
    return [vals[n] for n in names]

def fit(rows,family,well):
    names=feature_names(family,well)
    if family=='zero': return names,np.zeros(0),0
    X=np.asarray([feat(r,family,well) for r in rows],float)
    y=np.asarray([r[well+'_deficit'] for r in rows],float)
    rank=int(np.linalg.matrix_rank(X))
    if rank!=X.shape[1]: raise ValueError(f'rank {rank}/{X.shape[1]}')
    b=np.linalg.lstsq(X,y,rcond=None)[0]
    return names,b,rank

def pred(r,family,well,b):
    if family=='zero': d=0.0
    else: d=float(np.dot(feat(r,family,well),b))
    d=max(0.0,min(r[well+'_req'],d))
    return r[well+'_req']-d

def metrics(rows,family,well,b):
    e=np.asarray([pred(r,family,well,b)-r[well+'_real'] for r in rows],float)
    return dict(n=len(e),MAE=float(np.mean(np.abs(e))),RMSE=float(np.sqrt(np.mean(e*e))),
                max_abs=float(np.max(np.abs(e))),bias=float(np.mean(e)))

def loo(rows,family,well):
    es=[]; fails=0
    for i,r in enumerate(rows):
        tr=rows[:i]+rows[i+1:]
        try: _,b,_=fit(tr,family,well); es.append(pred(r,family,well,b)-r[well+'_real'])
        except Exception: fails+=1
    if not es:return dict(n=0,MAE=None,RMSE=None,max_abs=None,bias=None,failures=fails)
    e=np.asarray(es,float)
    return dict(n=len(e),MAE=float(np.mean(np.abs(e))),RMSE=float(np.sqrt(np.mean(e*e))),
                max_abs=float(np.max(np.abs(e))),bias=float(np.mean(e)),failures=fails)

def choose(cands):
    eligible=[x for x in cands if x['eligible']]
    best=min(x['E3_RMSE'] for x in eligible)
    near=[x for x in eligible if x['E3_RMSE'] <= best*1.05 + 1e-12]
    near.sort(key=lambda x:(x['parameters'],x['E3_RMSE'],x['LOO_RMSE']))
    return near[0]


def aggregate_feature_names(family):
    if family=='total_req_linear': return ['intercept','Q']
    if family=='total_req_quadratic': return ['intercept','Q','Q2']
    if family=='requested_linear_7d': return ['intercept']+[f'q{i}' for i in range(2,9)]
    if family=='requested_linear_plus_total2': return ['intercept']+[f'q{i}' for i in range(2,9)]+['Q2']
    raise KeyError(family)

def aggregate_feat(r,family):
    Q=(r['Qtotal_req']-600.0)/20.0
    vals={'intercept':1.0,'Q':Q,'Q2':Q*Q}
    for i in range(2,9): vals[f'q{i}']=(r[f'INJECT{i}_req']-80.0)/20.0
    return [vals[n] for n in aggregate_feature_names(family)]

def aggregate_fit(rows,family):
    X=np.asarray([aggregate_feat(r,family) for r in rows],float)
    y=np.asarray([r['Qtotal_real'] for r in rows],float)
    rank=int(np.linalg.matrix_rank(X))
    if rank!=X.shape[1]: raise ValueError(f'rank {rank}/{X.shape[1]}')
    b=np.linalg.lstsq(X,y,rcond=None)[0]
    return b,rank

def aggregate_pred(r,family,b):
    return float(np.dot(aggregate_feat(r,family),b))

def aggregate_metrics(rows,family,b):
    e=np.asarray([aggregate_pred(r,family,b)-r['Qtotal_real'] for r in rows],float)
    return dict(n=len(e),MAE=float(np.mean(np.abs(e))),RMSE=float(np.sqrt(np.mean(e*e))),
                max_abs=float(np.max(np.abs(e))),bias=float(np.mean(e)))

def aggregate_loo(rows,family):
    es=[]; fails=0
    for i,r in enumerate(rows):
        tr=rows[:i]+rows[i+1:]
        try:
            b,_=aggregate_fit(tr,family); es.append(aggregate_pred(r,family,b)-r['Qtotal_real'])
        except Exception: fails+=1
    if not es:return dict(n=0,MAE=None,RMSE=None,max_abs=None,bias=None,failures=fails)
    e=np.asarray(es,float)
    return dict(n=len(e),MAE=float(np.mean(np.abs(e))),RMSE=float(np.sqrt(np.mean(e*e))),
                max_abs=float(np.max(np.abs(e))),bias=float(np.mean(e)),failures=fails)

def main():
    cal,dev,allr=dataset()
    # Dataset audit output
    fields=['case_id','source','split','Qtotal_req','Qtotal_real','Qtotal_deficit']
    for w in WELLS: fields += [w+'_req',w+'_real',w+'_deficit']
    with OUT_DATA.open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=fields); wr.writeheader(); wr.writerows([{k:r[k] for k in fields} for r in allr])

    families=['zero','total_linear','own_total_linear','own_total_quadratic','all_requested_linear']
    rowsout=[]; selected={}
    for well in WELLS:
        cands=[]
        for fam in families:
            try:
                names,b,rank=fit(cal,fam,well)
                tr=metrics(cal,fam,well,b); cv=loo(cal,fam,well); e3=metrics(dev,fam,well,b)
                eligible=(cv['failures']==0 and cv['n']==len(cal))
                row={'well':well,'family':fam,'parameters':len(names),'rank':rank,'eligible':eligible,
                     'train_RMSE':tr['RMSE'],'LOO_RMSE':cv['RMSE'],'LOO_MAE':cv['MAE'],
                     'E3_RMSE':e3['RMSE'],'E3_MAE':e3['MAE'],'E3_max_abs':e3['max_abs'],'E3_bias':e3['bias']}
            except Exception as ex:
                row={'well':well,'family':fam,'parameters':len(feature_names(fam,well)),'rank':None,'eligible':False,
                     'train_RMSE':None,'LOO_RMSE':None,'LOO_MAE':None,'E3_RMSE':None,'E3_MAE':None,
                     'E3_max_abs':None,'E3_bias':None,'error':repr(ex)}
            rowsout.append(row); cands.append(row)
        win=choose(cands)
        # Physical simplification: q2/q4/q5 use identity if zero model has negligible E3 error.
        zero=next(x for x in cands if x['family']=='zero')
        if well not in AFFECTED and zero['E3_RMSE'] <= 1e-6: win=zero
        cal_names,cal_b,cal_rank=fit(cal,win['family'],well)
        names,b,rank=fit(allr,win['family'],well)
        selected[well]={'family':win['family'],'feature_names':names,'coefficients':[float(x) for x in b],
                        'calibration_feature_names':cal_names,'calibration_coefficients':[float(x) for x in cal_b],
                        'selection_basis':'lowest E3 RMSE; within 5% prefer fewer parameters; E3 is development validation, not reserved',
                        'calibration_LOO_RMSE':win['LOO_RMSE'],'development_E3_RMSE':win['E3_RMSE'],
                        'refit_n':51,'refit_metrics':metrics(allr,win['family'],well,b)}

    with OUT_CV.open('w',newline='') as f:
        fields2=['well','family','parameters','rank','eligible','train_RMSE','LOO_RMSE','LOO_MAE','E3_RMSE','E3_MAE','E3_max_abs','E3_bias']
        wr=csv.DictWriter(f,fieldnames=fields2,extrasaction='ignore'); wr.writeheader(); wr.writerows(rowsout)

    # Aggregate predicted total realized on E3 using calibration-only winners (honest development estimate)
    e3_total_errors=[]
    for r in dev:
        total=0.0
        for well in WELLS:
            fam=selected[well]['family']
            _,b,_=fit(cal,fam,well)
            total+=pred(r,fam,well,b)
        e3_total_errors.append(total-r['Qtotal_real'])
    ea=np.asarray(e3_total_errors,float)
    aggregate={'E3_total_realized_MAE':float(np.mean(np.abs(ea))),
               'E3_total_realized_RMSE':float(np.sqrt(np.mean(ea*ea))),
               'E3_total_realized_max_abs':float(np.max(np.abs(ea))),
               'E3_total_realized_bias':float(np.mean(ea))}

    aggregate_families=['total_req_linear','total_req_quadratic','requested_linear_7d','requested_linear_plus_total2']
    aggregate_candidates=[]
    for fam in aggregate_families:
        try:
            b,rank=aggregate_fit(cal,fam); cv=aggregate_loo(cal,fam); e3=aggregate_metrics(dev,fam,b)
            aggregate_candidates.append({'family':fam,'parameters':len(aggregate_feature_names(fam)),'rank':rank,
                                         'eligible':cv['failures']==0 and cv['n']==len(cal),
                                         'LOO_RMSE':cv['RMSE'],'LOO_MAE':cv['MAE'],
                                         'E3_RMSE':e3['RMSE'],'E3_MAE':e3['MAE'],'E3_max_abs':e3['max_abs'],'E3_bias':e3['bias']})
        except Exception as ex:
            aggregate_candidates.append({'family':fam,'parameters':len(aggregate_feature_names(fam)),'rank':None,
                                         'eligible':False,'LOO_RMSE':None,'LOO_MAE':None,'E3_RMSE':None,
                                         'E3_MAE':None,'E3_max_abs':None,'E3_bias':None,'error':repr(ex)})
    agg_eligible=[x for x in aggregate_candidates if x['eligible']]
    agg_best=min(x['E3_RMSE'] for x in agg_eligible)
    agg_near=[x for x in agg_eligible if x['E3_RMSE']<=agg_best*1.05+1e-12]
    agg_near.sort(key=lambda x:(x['parameters'],x['E3_RMSE'],x['LOO_RMSE']))
    agg_win=agg_near[0]
    agg_cal_b,agg_cal_rank=aggregate_fit(cal,agg_win['family'])
    agg_b,agg_rank=aggregate_fit(allr,agg_win['family'])
    aggregate_model={'family':agg_win['family'],'feature_names':aggregate_feature_names(agg_win['family']),
                     'coefficients':[float(x) for x in agg_b],
                     'calibration_coefficients':[float(x) for x in agg_cal_b],
                     'calibration_LOO_RMSE':agg_win['LOO_RMSE'],'development_E3_RMSE':agg_win['E3_RMSE'],
                     'refit_n':51,'refit_metrics':aggregate_metrics(allr,agg_win['family'],agg_b),
                     'candidates':aggregate_candidates}

    out={'status':'CAMADA1_DEVELOPMENT_SELECTED_NOT_E4_VALIDATED',
         'sources':{'stage2':sha(S2),'p2_e1':sha(E1),'p2_e3':sha(E3)},
         'forbidden_reserved_ids':sorted(FORBIDDEN),'p2_e2_used':False,
         'calibration_n':39,'development_validation_n':12,'refit_n':51,
         'selection_rule':'lowest E3 RMSE; if within 5%, prefer fewer parameters; then refit chosen family on all 51',
         'models':selected,'aggregate_development':aggregate,'aggregate_model':aggregate_model,
         'next_required_step':'Build Layer 2 on realized variables, using direct Qtotal_realized prediction for FWIT, then validate full architecture on new P2-E4.'}
    OUT_JSON.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')

    md=['# P2 Camada 1 — requested → realized_mean','',
        '**Status:** desenvolvimento; famílias escolhidas e reajustadas em 51 casos, ainda não validadas em P2-E4.','',
        'E2 não foi usado no ajuste. E3 foi usado como validação de desenvolvimento.','',
        '|Poço|Família selecionada|RMSE LOO calib.|RMSE E3|RMSE refit 51|',
        '|---|---|---:|---:|---:|']
    for w in WELLS:
        m=selected[w]
        def ff(x): return '—' if x is None else f'{x:.4f}'
        md.append(f"|{w}|{m['family']}|{ff(m['calibration_LOO_RMSE'])}|{ff(m['development_E3_RMSE'])}|{ff(m['refit_metrics']['RMSE'])}|")
    md += ['', '## Erro agregado da vazão total realizada no E3',
           f"- MAE: {aggregate['E3_total_realized_MAE']:.4f} Sm³/d",
           f"- RMSE: {aggregate['E3_total_realized_RMSE']:.4f} Sm³/d",
           f"- máximo absoluto: {aggregate['E3_total_realized_max_abs']:.4f} Sm³/d",
           f"- viés: {aggregate['E3_total_realized_bias']:+.4f} Sm³/d",
           '', '## Modelo direto de Qtotal_realized',
           f"- família selecionada: {aggregate_model['family']}",
           f"- RMSE E3: {aggregate_model['development_E3_RMSE']:.4f} Sm³/d",
           f"- RMSE refit 51: {aggregate_model['refit_metrics']['RMSE']:.4f} Sm³/d",
           '', '## Interpretação',
           'A Camada 1 converte setpoints solicitados em vazões médias realizadas antes de FOPT/FWIT.',
           'INJECT2/4/5 podem permanecer identidade se o erro observado continuar nulo.',
           'Os demais poços usam a família mais simples compatível com o desempenho no E3.',
           '', '## Próximo passo',
           'Construir Camada 2: realized_mean → FOPT/FWIT. Só depois congelar a arquitetura completa e criar P2-E4 reservado.',
           '']
    OUT_MD.write_text('\n'.join(md))
    print(json.dumps({'status':out['status'],'aggregate_development':aggregate,
                      'selected':{w:selected[w]['family'] for w in WELLS},
                      'aggregate_model':aggregate_model['family'],
                      'aggregate_model_E3_RMSE':aggregate_model['development_E3_RMSE']},indent=2,ensure_ascii=False))

if __name__=='__main__': main()
