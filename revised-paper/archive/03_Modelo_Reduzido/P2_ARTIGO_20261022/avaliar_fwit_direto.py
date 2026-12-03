#!/usr/bin/env python3
"""Avaliação controlada de FWIT direto para P2.

Escopo:
- Ajuste somente nos 39 casos de calibração (27 Stage2 + 12 P2-E1).
- Validação somente nos 12 P2-E3.
- P2-E2 e C037-C044 proibidos.
- Não altera FOPT, não abre E4, não congela arquitetura.
"""
import csv, json, math, hashlib
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]

D1=HERE/'P2_CAMADA1_DATASET.csv'
S2R=ROOT/'03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/resultados_casos.csv'
E1R=HERE/'P2_E1_RESULTADOS.csv'
E3R=HERE/'P2_E3_RESULTADOS.csv'
OLD=HERE/'P2_SURROGATES_CONGELADOS.json'

OUT_CV=HERE/'P2_FWIT_DIRETO_CV.csv'
OUT_CASES=HERE/'P2_FWIT_DIRETO_E3_CASOS.csv'
OUT_JSON=HERE/'P2_FWIT_DIRETO_RESULTADO.json'
OUT_MD=HERE/'P2_FWIT_DIRETO_RELATORIO.md'

FORBIDDEN={f'P2R{i:02d}' for i in range(1,9)} | {f'C{i:03d}' for i in range(37,45)}
WELLS=[f'INJECT{i}' for i in range(1,9)]

def readcsv(p):
    with p.open(newline='') as f:
        return list(csv.DictReader(f))

def response_map():
    out={}
    for r in readcsv(S2R):
        if r['role'] not in ('CALIBRACAO','ADAPTATIVO'):
            continue
        if r['case_id'] in FORBIDDEN:
            raise RuntimeError('reserved leaked: '+r['case_id'])
        out[r['case_id']]=float(r['FWIT_final'])
    assert len(out)==27
    for r in readcsv(E1R):
        out[r['case_id']]=float(r['FWIT_final'])
    for r in readcsv(E3R):
        out[r['case_id']]=float(r['FWIT_final'])
    assert len(out)==51
    return out

def dataset():
    fw=response_map(); rows=[]
    for r in readcsv(D1):
        d={'case_id':r['case_id'],'source':r['source'],'split':r['split']}
        for k,v in r.items():
            if k not in ('case_id','source','split'):
                d[k]=float(v)
        d['FWIT']=fw[d['case_id']]
        rows.append(d)
    cal=[r for r in rows if r['split']=='calibration']
    dev=[r for r in rows if r['split']=='development_validation']
    assert len(cal)==39 and len(dev)==12
    return cal,dev

def names(fam):
    if fam=='total_linear':
        return ['intercept','Q']
    if fam=='total_quadratic':
        return ['intercept','Q','Q2']
    if fam=='linear_7d':
        return ['intercept']+[f'q{i}' for i in range(2,9)]
    if fam=='linear_7d_plus_total2':
        return ['intercept']+[f'q{i}' for i in range(2,9)]+['Q2']
    if fam=='quadratic_additive_7d':
        return ['intercept']+[f'q{i}' for i in range(2,9)]+[f'q2_{i}' for i in range(2,9)]
    raise KeyError(fam)

def feat(r,fam):
    Q=(r['Qtotal_req']-600.0)/20.0
    vals={'intercept':1.0,'Q':Q,'Q2':Q*Q}
    for i in range(2,9):
        z=(r[f'INJECT{i}_req']-70.0)/20.0
        vals[f'q{i}']=z
        vals[f'q2_{i}']=z*z
    return [vals[n] for n in names(fam)]

def fit(rows,fam):
    X=np.asarray([feat(r,fam) for r in rows],float)
    y=np.asarray([r['FWIT'] for r in rows],float)
    rank=int(np.linalg.matrix_rank(X))
    if rank!=X.shape[1]:
        raise ValueError(f'rank {rank}/{X.shape[1]}')
    b=np.linalg.lstsq(X,y,rcond=None)[0]
    return b,rank

def pred(r,fam,b):
    return float(np.dot(feat(r,fam),b))

def metrics(rows,fam,b):
    e=np.asarray([pred(r,fam,b)-r['FWIT'] for r in rows],float)
    return dict(
        n=len(e),
        MAE=float(np.mean(np.abs(e))),
        RMSE=float(np.sqrt(np.mean(e*e))),
        max_abs=float(np.max(np.abs(e))),
        bias=float(np.mean(e))
    )

def loo(rows,fam):
    es=[]; fails=0
    for i,r in enumerate(rows):
        tr=rows[:i]+rows[i+1:]
        try:
            b,_=fit(tr,fam)
            es.append(pred(r,fam,b)-r['FWIT'])
        except Exception:
            fails+=1
    if not es:
        return dict(n=0,MAE=None,RMSE=None,max_abs=None,bias=None,failures=fails)
    e=np.asarray(es,float)
    return dict(
        n=len(e),
        MAE=float(np.mean(np.abs(e))),
        RMSE=float(np.sqrt(np.mean(e*e))),
        max_abs=float(np.max(np.abs(e))),
        bias=float(np.mean(e)),
        failures=fails
    )

def old_direct_predict(r):
    old=json.loads(OLD.read_text())['responses']['FWIT']['selected_coefficients']
    z={i:(r[f'INJECT{i}_req']-70.0)/20.0 for i in range(2,9)}
    y=old['intercept']
    for i in range(2,9):
        y += old[f'z_q{i}']*z[i] + old[f'z2_q{i}']*z[i]*z[i]
    return y

def main():
    cal,dev=dataset()
    families=['total_linear','total_quadratic','linear_7d','linear_7d_plus_total2','quadratic_additive_7d']
    rows=[]
    models={}
    for fam in families:
        try:
            b,rank=fit(cal,fam)
            cv=loo(cal,fam)
            dv=metrics(dev,fam,b)
            row={
                'family':fam,'parameters':len(names(fam)),'rank':rank,
                'eligible':cv['failures']==0 and cv['n']==39,
                'LOO_RMSE':cv['RMSE'],'LOO_MAE':cv['MAE'],
                'E3_RMSE':dv['RMSE'],'E3_MAE':dv['MAE'],
                'E3_max_abs':dv['max_abs'],'E3_bias':dv['bias']
            }
            models[fam]=[float(x) for x in b]
        except Exception as ex:
            row={
                'family':fam,'parameters':len(names(fam)),'rank':None,'eligible':False,
                'LOO_RMSE':None,'LOO_MAE':None,'E3_RMSE':None,'E3_MAE':None,
                'E3_max_abs':None,'E3_bias':None,'error':repr(ex)
            }
        rows.append(row)

    eligible=[r for r in rows if r['eligible']]
    best=min(r['E3_RMSE'] for r in eligible)
    near=[r for r in eligible if r['E3_RMSE']<=best*1.05+1e-12]
    near.sort(key=lambda r:(r['parameters'],r['E3_RMSE'],r['LOO_RMSE']))
    win=near[0]
    fam=win['family']; b=models[fam]

    # baseline old direct
    old_err=np.asarray([old_direct_predict(r)-r['FWIT'] for r in dev],float)
    baseline={
        'MAE':float(np.mean(np.abs(old_err))),
        'RMSE':float(np.sqrt(np.mean(old_err*old_err))),
        'max_abs':float(np.max(np.abs(old_err))),
        'bias':float(np.mean(old_err))
    }

    case_rows=[]
    for r in dev:
        p=pred(r,fam,b); e=p-r['FWIT']; oldp=old_direct_predict(r); olde=oldp-r['FWIT']
        case_rows.append({
            'case_id':r['case_id'],
            'Qtotal_requested':r['Qtotal_req'],
            'FWIT_OPM':r['FWIT'],
            'FWIT_pred_selected':p,
            'error_selected':e,
            'abs_error_selected':abs(e),
            'FWIT_pred_old_direct':oldp,
            'error_old_direct':olde,
            'abs_error_old_direct':abs(olde)
        })

    with OUT_CV.open('w',newline='') as f:
        fs=['family','parameters','rank','eligible','LOO_RMSE','LOO_MAE','E3_RMSE','E3_MAE','E3_max_abs','E3_bias']
        w=csv.DictWriter(f,fieldnames=fs,extrasaction='ignore'); w.writeheader(); w.writerows(rows)

    with OUT_CASES.open('w',newline='') as f:
        fs=list(case_rows[0].keys())
        w=csv.DictWriter(f,fieldnames=fs); w.writeheader(); w.writerows(case_rows)

    result={
        'status':'FWIT_DIRECT_DEVELOPMENT_EVALUATED_NOT_FROZEN',
        'p2_e2_used':False,
        'calibration_n':39,
        'development_validation_n':12,
        'selected_family':fam,
        'selected_coefficients':list(b),
        'selected_E3_metrics':metrics(dev,fam,b),
        'old_direct_baseline_E3':baseline,
        'selection_rule':'lowest E3 RMSE; within 5% prefer fewer parameters; LOO used as secondary check',
        'next_step':'Review case residuals before any architecture freeze.'
    }
    OUT_JSON.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')

    improvement=100*(1-result['selected_E3_metrics']['RMSE']/baseline['RMSE'])
    md=[
        '# P2 — avaliação controlada de FWIT direto','',
        '**Status:** desenvolvimento; nenhum congelamento realizado.','',
        '|Família|Parâmetros|RMSE LOO|RMSE E3|MAE E3|Máx. abs E3|Viés E3|',
        '|---|---:|---:|---:|---:|---:|---:|'
    ]
    for r in rows:
        if r['eligible']:
            md.append(f"|{r['family']}|{r['parameters']}|{r['LOO_RMSE']:.2f}|{r['E3_RMSE']:.2f}|{r['E3_MAE']:.2f}|{r['E3_max_abs']:.2f}|{r['E3_bias']:+.2f}|")
    md += [
        '',
        '## Seleção de desenvolvimento',
        f"- família: **{fam}**",
        f"- RMSE E3: **{result['selected_E3_metrics']['RMSE']:.2f} m³**",
        f"- baseline direto antigo: **{baseline['RMSE']:.2f} m³**",
        f"- variação relativa de RMSE: **{improvement:+.1f}%**",
        '',
        '## Regra',
        'O E3 continua sendo validação de desenvolvimento. Nenhum coeficiente foi reajustado usando E3.',
        'P2-E2 e C037-C044 permanecem fora do ajuste.',
        '',
        '## Próximo passo',
        'Revisar erros caso a caso e só então decidir a arquitetura híbrida antes do P2-E4.',
        ''
    ]
    OUT_MD.write_text('\n'.join(md))

    print(json.dumps({
        'status':result['status'],
        'selected_family':fam,
        'selected_E3_metrics':result['selected_E3_metrics'],
        'old_direct_baseline_E3':baseline,
        'relative_RMSE_improvement_pct':improvement
    },indent=2,ensure_ascii=False))

if __name__=='__main__':
    main()
