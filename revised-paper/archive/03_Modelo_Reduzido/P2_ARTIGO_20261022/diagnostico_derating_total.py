#!/usr/bin/env python3
"""Diagnóstico controlado do derating total para P2.

Objetivo:
- melhorar requested -> Qtotal_realized sem novas simulações;
- ajustar somente nos 39 casos de calibração;
- usar os 12 P2-E3 apenas como desenvolvimento;
- NÃO usar P2-E2/P2R01-08/C037-44;
- NÃO alterar FOPT, E4 ou manuscrito.

Gate prático:
Para superar o baseline FWIT RMSE ~= 7782 m3 em T=3600 d,
Qtotal_realized precisa ter RMSE E3 < ~2.16 Sm3/d.
"""
import csv, json, math
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
S2=ROOT/'03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/REQUESTED_VS_REALIZED.csv'
E1=HERE/'P2_E1_REQUESTED_VS_REALIZED.csv'
E3=HERE/'P2_E3_REQUESTED_VS_REALIZED.csv'

OUT_CV=HERE/'P2_DERATING_TOTAL_CV.csv'
OUT_CASES=HERE/'P2_DERATING_TOTAL_E3_CASOS.csv'
OUT_JSON=HERE/'P2_DERATING_TOTAL_RESULTADO.json'
OUT_MD=HERE/'P2_DERATING_TOTAL_RELATORIO.md'

WELLS=[f'INJECT{i}' for i in range(1,9)]
FORBIDDEN={f'P2R{i:02d}' for i in range(1,9)} | {f'C{i:03d}' for i in range(37,45)}

def readcsv(p):
    with p.open(newline='') as f:
        return list(csv.DictReader(f))

def group_stage2():
    out={}
    for r in readcsv(S2):
        if r['role'] not in ('CALIBRACAO','ADAPTATIVO'):
            continue
        cid=r['case_id']
        if cid in FORBIDDEN:
            raise RuntimeError('reserved leaked: '+cid)
        d=out.setdefault(cid,{'case_id':cid,'split':'calibration'})
        i=int(r['well'].replace('INJECT',''))
        d[f'q{i}']=float(r['requested_m3_d'])
        d[f'r{i}']=float(r['realized_mean_m3_d'])
    return list(out.values())

def group_generic(path,split):
    out={}
    for r in readcsv(path):
        cid=r['case_id']
        if cid in FORBIDDEN:
            raise RuntimeError('reserved leaked: '+cid)
        d=out.setdefault(cid,{'case_id':cid,'split':split})
        i=int(r['well'].replace('INJECT',''))
        d[f'q{i}']=float(r['requested'])
        d[f'r{i}']=float(r['realized_mean'])
    return list(out.values())

def build():
    cal=group_stage2()+group_generic(E1,'calibration')
    dev=group_generic(E3,'development')
    assert len(cal)==39 and len(dev)==12
    for r in cal+dev:
        r['Qreq']=sum(r[f'q{i}'] for i in range(1,9))
        r['Qreal']=sum(r[f'r{i}'] for i in range(1,9))
        r['deficit']=r['Qreq']-r['Qreal']
    return cal,dev

def zq(r,i):
    return (r[f'q{i}']-79.5)/20.0

def features(r,fam):
    Q=(r['Qreq']-600.0)/20.0
    excess={i:max(0.0,(r[f'q{i}']-79.5)/20.0) for i in (3,6,7,8)}
    vals={'intercept':1.0,'Q':Q,'Q2':Q*Q}

    if fam=='current_direct':
        names=['intercept']+[f'q{i}' for i in range(2,9)]+['Q2']
        for i in range(2,9): vals[f'q{i}']=(r[f'q{i}']-80.0)/20.0

    elif fam=='affected_hinge':
        names=['intercept','Q']+[f'h{i}' for i in (3,6,7,8)]
        for i in (3,6,7,8): vals[f'h{i}']=excess[i]

    elif fam=='affected_hinge_q2':
        names=['intercept','Q','Q2']+[f'h{i}' for i in (3,6,7,8)]
        for i in (3,6,7,8): vals[f'h{i}']=excess[i]

    elif fam=='excess_summary':
        s=sum(excess.values())
        ss=sum(v*v for v in excess.values())
        mx=max(excess.values())
        n=sum(v>0 for v in excess.values())
        vals.update({'hexcess':s,'hexcess2':ss,'hmax':mx,'n_hi':float(n)})
        names=['intercept','Q','Q2','hexcess','hexcess2','hmax','n_hi']

    elif fam=='affected_additive_quadratic':
        names=['intercept','Q']
        for i in (3,6,7,8):
            z=zq(r,i); vals[f'z{i}']=z; vals[f'z2_{i}']=z*z
            names += [f'z{i}',f'z2_{i}']

    elif fam=='affected_pairwise':
        names=['intercept','Q']
        for i in (3,6,7,8):
            vals[f'z{i}']=zq(r,i); names.append(f'z{i}')
        pairs=[(3,6),(3,7),(3,8),(6,7),(6,8),(7,8)]
        for i,j in pairs:
            vals[f'p{i}{j}']=zq(r,i)*zq(r,j)
            names.append(f'p{i}{j}')

    elif fam=='pressure_load_compact':
        # Resumo físico: carga total + excesso simultâneo dos poços mais limitados.
        s=sum(excess.values())
        pair=sum(excess[i]*excess[j] for i,j in [(3,6),(3,7),(3,8),(6,7),(6,8),(7,8)])
        vals.update({'hexcess':s,'hpairs':pair,'h6':excess[6],'h8':excess[8]})
        names=['intercept','Q','Q2','hexcess','hpairs','h6','h8']

    else:
        raise KeyError(fam)
    return names,np.asarray([vals[n] for n in names],float)

def fit(rows,fam,ridge=0.0):
    X=np.vstack([features(r,fam)[1] for r in rows])
    y=np.asarray([r['deficit'] for r in rows],float)
    names=features(rows[0],fam)[0]
    rank=int(np.linalg.matrix_rank(X))
    if ridge==0:
        if rank!=X.shape[1]:
            raise ValueError(f'rank {rank}/{X.shape[1]}')
        b=np.linalg.lstsq(X,y,rcond=None)[0]
    else:
        P=np.eye(X.shape[1]); P[0,0]=0.0
        b=np.linalg.solve(X.T@X + ridge*P, X.T@y)
    return names,b,rank

def predict_def(r,fam,b):
    x=features(r,fam)[1]
    d=float(x@b)
    return max(0.0,min(r['Qreq'],d))

def metrics(rows,fam,b):
    e=np.asarray([(r['Qreq']-predict_def(r,fam,b))-r['Qreal'] for r in rows],float)
    return {'n':len(e),'MAE':float(np.mean(np.abs(e))),
            'RMSE':float(np.sqrt(np.mean(e*e))),
            'max_abs':float(np.max(np.abs(e))),
            'bias':float(np.mean(e))}

def loo(rows,fam,ridge=0.0):
    e=[]; fails=0
    for i,r in enumerate(rows):
        tr=rows[:i]+rows[i+1:]
        try:
            _,b,_=fit(tr,fam,ridge)
            e.append((r['Qreq']-predict_def(r,fam,b))-r['Qreal'])
        except Exception:
            fails+=1
    if not e:
        return {'n':0,'RMSE':None,'MAE':None,'failures':fails}
    a=np.asarray(e,float)
    return {'n':len(a),'RMSE':float(np.sqrt(np.mean(a*a))),
            'MAE':float(np.mean(np.abs(a))),'failures':fails}

def main():
    cal,dev=build()
    families=[
        'current_direct',
        'affected_hinge',
        'affected_hinge_q2',
        'excess_summary',
        'affected_additive_quadratic',
        'affected_pairwise',
        'pressure_load_compact',
    ]
    ridges=[0.0,0.01,0.1,1.0,10.0]
    rows=[]; models={}

    for fam in families:
        for ridge in ridges:
            # Ridge variants only matter for higher-dimensional families;
            # still report all for transparent comparison.
            key=f'{fam}|ridge={ridge:g}'
            try:
                names,b,rank=fit(cal,fam,ridge)
                cv=loo(cal,fam,ridge)
                dv=metrics(dev,fam,b)
                row={'family':fam,'ridge':ridge,'parameters':len(names),'rank':rank,
                     'eligible':cv['failures']==0 and cv['n']==39,
                     'LOO_RMSE':cv['RMSE'],'LOO_MAE':cv['MAE'],
                     'E3_RMSE':dv['RMSE'],'E3_MAE':dv['MAE'],
                     'E3_max_abs':dv['max_abs'],'E3_bias':dv['bias']}
                models[key]=(names,b)
            except Exception as ex:
                row={'family':fam,'ridge':ridge,'parameters':None,'rank':None,'eligible':False,
                     'LOO_RMSE':None,'LOO_MAE':None,'E3_RMSE':None,'E3_MAE':None,
                     'E3_max_abs':None,'E3_bias':None,'error':repr(ex)}
            rows.append(row)

    eligible=[r for r in rows if r['eligible']]
    best=min(eligible,key=lambda r:(r['E3_RMSE'],r['parameters'],r['LOO_RMSE']))
    best_key=f"{best['family']}|ridge={best['ridge']:g}"
    names,b=models[best_key]

    case_rows=[]
    for r in dev:
        d=predict_def(r,best['family'],b)
        qhat=r['Qreq']-d
        err=qhat-r['Qreal']
        case_rows.append({
            'case_id':r['case_id'],'Qreq':r['Qreq'],'Qreal_OPM':r['Qreal'],
            'Qreal_pred':qhat,'error':err,'abs_error':abs(err),
            'deficit_OPM':r['deficit'],'deficit_pred':d,
            'FWIT_error_equiv_3600':3600.0*err,
        })

    with OUT_CV.open('w',newline='') as f:
        fs=['family','ridge','parameters','rank','eligible','LOO_RMSE','LOO_MAE',
            'E3_RMSE','E3_MAE','E3_max_abs','E3_bias']
        w=csv.DictWriter(f,fieldnames=fs,extrasaction='ignore'); w.writeheader(); w.writerows(rows)

    with OUT_CASES.open('w',newline='') as f:
        fs=list(case_rows[0]); w=csv.DictWriter(f,fieldnames=fs); w.writeheader(); w.writerows(case_rows)

    gate=7782.234941143525/3600.0
    result={
        'status':'DERATING_TOTAL_DEVELOPMENT_DIAGNOSTIC_NOT_FROZEN',
        'calibration_n':39,'development_validation_n':12,
        'p2_e2_used':False,
        'selected_family':best['family'],'selected_ridge':best['ridge'],
        'feature_names':names,'coefficients':[float(x) for x in b],
        'E3_metrics':{k:best[k] for k in ['E3_RMSE','E3_MAE','E3_max_abs','E3_bias']},
        'FWIT_baseline_equivalent_Qreal_RMSE_gate':gate,
        'beats_FWIТ_baseline_equivalent_gate':best['E3_RMSE'] < gate,
        'note':'E3 is development only; no E4 opened and no model frozen.'
    }
    OUT_JSON.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')

    md=[
        '# P2 — diagnóstico de derating total','',
        '**Status:** desenvolvimento; sem novas simulações e sem congelamento.','',
        f"Gate prático para superar o baseline FWIT: RMSE(Qtotal_realized) < **{gate:.3f} Sm³/d**.",
        '',
        f"Melhor candidato de desenvolvimento: **{best['family']}**, ridge={best['ridge']:g}.",
        f"RMSE E3: **{best['E3_RMSE']:.3f} Sm³/d**.",
        f"MAE E3: **{best['E3_MAE']:.3f} Sm³/d**.",
        f"Viés E3: **{best['E3_bias']:+.3f} Sm³/d**.",
        f"Gate atingido: **{'SIM' if best['E3_RMSE'] < gate else 'NÃO'}**.",
        '',
        '## Regra de decisão',
        '- Se o gate for atingido com comportamento caso a caso coerente: revisar antes de congelar.',
        '- Se o gate não for atingido: não aumentar complexidade indefinidamente; desenhar pequena campanha OPM focada no derating simultâneo.',
        ''
    ]
    OUT_MD.write_text('\n'.join(md))

    print(json.dumps(result,indent=2,ensure_ascii=False))

if __name__=='__main__':
    main()
