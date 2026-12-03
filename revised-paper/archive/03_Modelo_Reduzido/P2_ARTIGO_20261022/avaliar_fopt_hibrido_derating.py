#!/usr/bin/env python3
import csv, json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
S2W=ROOT/'03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/REQUESTED_VS_REALIZED.csv'
S2R=ROOT/'03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/resultados_casos.csv'
E1W=HERE/'P2_E1_REQUESTED_VS_REALIZED.csv'
E1R=HERE/'P2_E1_RESULTADOS.csv'
E3W=HERE/'P2_E3_REQUESTED_VS_REALIZED.csv'
E3R=HERE/'P2_E3_RESULTADOS.csv'
BASELINE=692.3822286584472

def readcsv(p):
    with p.open(newline='') as f: return list(csv.DictReader(f))

def group_wells(path,stage2=False):
    out={}
    for r in readcsv(path):
        if stage2 and r['role'] not in ('CALIBRACAO','ADAPTATIVO'): continue
        d=out.setdefault(r['case_id'],{'case_id':r['case_id']})
        i=int(r['well'].replace('INJECT',''))
        d[f'q{i}']=float(r['requested_m3_d'] if stage2 else r['requested'])
        d[f'r{i}']=float(r['realized_mean_m3_d'] if stage2 else r['realized_mean'])
    for d in out.values():
        d['Qreq']=sum(d[f'q{i}'] for i in range(1,9))
        d['Qreal']=sum(d[f'r{i}'] for i in range(1,9))
        d['deficit']=d['Qreq']-d['Qreal']
    return out

def response_map(path,stage2=False):
    out={}
    for r in readcsv(path):
        if stage2 and r['role'] not in ('CALIBRACAO','ADAPTATIVO'): continue
        out[r['case_id']]=float(r['FOPT_final'])
    return out

def der_features(r):
    Q=(r['Qreq']-600.0)/20.0
    ex={i:max(0.0,(r[f'q{i}']-79.5)/20.0) for i in (3,6,7,8)}
    pair=sum(ex[i]*ex[j] for i,j in [(3,6),(3,7),(3,8),(6,7),(6,8),(7,8)])
    return np.array([1,Q,Q*Q,sum(ex.values()),pair,ex[6],ex[8]],float)

def fit_der(rows):
    X=np.vstack([der_features(r) for r in rows]); y=np.array([r['deficit'] for r in rows])
    P=np.eye(X.shape[1]); P[0,0]=0
    return np.linalg.solve(X.T@X+1.0*P,X.T@y)

def qreal_pred(r,b):
    d=float(der_features(r)@b)
    d=max(0.0,min(r['Qreq'],d))
    return r['Qreq']-d

def fopt_features(r,qreal_hat,fam):
    q=[(r[f'q{i}']-80.0)/20.0 for i in range(2,9)]
    qr=(qreal_hat-600.0)/20.0
    if fam=='requested_plus_qreal':
        return np.array([1,*q,qr],float)
    if fam=='requested_plus_qreal2':
        return np.array([1,*q,qr,qr*qr],float)
    if fam=='compact':
        return np.array([1,(r['Qreq']-600)/20.0,qr,qr*qr,
                         (r['q3']-80)/20.0,(r['q6']-80)/20.0,
                         (r['q7']-80)/20.0,(r['q8']-80)/20.0],float)
    raise KeyError(fam)

def metrics(y,p):
    e=np.array(p)-np.array(y)
    return {'MAE':float(np.mean(abs(e))),'RMSE':float(np.sqrt(np.mean(e*e))),
            'max_abs':float(np.max(abs(e))),'bias':float(np.mean(e))}

def main():
    calw=group_wells(S2W,True); calw.update(group_wells(E1W,False))
    devw=group_wells(E3W,False)
    caly=response_map(S2R,True); caly.update(response_map(E1R,False))
    devy=response_map(E3R,False)
    cal=[calw[k] for k in sorted(calw)]; dev=[devw[k] for k in sorted(devw)]
    assert len(cal)==39 and len(dev)==12

    # OOF Layer1 predictions for fitting FOPT
    qhat_cal={}
    for i,r in enumerate(cal):
        tr=cal[:i]+cal[i+1:]
        b=fit_der(tr)
        qhat_cal[r['case_id']]=qreal_pred(r,b)
    bfull=fit_der(cal)
    qhat_dev={r['case_id']:qreal_pred(r,bfull) for r in dev}

    results=[]
    models={}
    for fam in ['requested_plus_qreal','requested_plus_qreal2','compact']:
        X=np.vstack([fopt_features(r,qhat_cal[r['case_id']],fam) for r in cal])
        y=np.array([caly[r['case_id']] for r in cal])
        beta=np.linalg.lstsq(X,y,rcond=None)[0]
        pred=[float(fopt_features(r,qhat_dev[r['case_id']],fam)@beta) for r in dev]
        yy=[devy[r['case_id']] for r in dev]
        m=metrics(yy,pred)
        results.append({'family':fam,**m,'parameters':len(beta)})
        models[fam]=(beta,pred)

    best=min(results,key=lambda x:x['RMSE'])
    fam=best['family']; beta,pred=models[fam]
    out={
      'status':'FOPT_HYBRID_DEVELOPMENT_EVALUATED_NOT_FROZEN',
      'calibration_n':39,'development_validation_n':12,'p2_e2_used':False,
      'selected_family':fam,
      'selected_metrics':best,
      'old_direct_baseline_RMSE':BASELINE,
      'improvement_vs_old_baseline_pct':100*(BASELINE-best['RMSE'])/BASELINE,
      'beats_old_direct_baseline':best['RMSE']<BASELINE,
      'all_candidates':results,
      'note':'Layer1 uses OOF predictions for calibration; E3 remains development only.'
    }
    (HERE/'P2_FOPT_HIBRIDO_RESULTADO.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(out,indent=2,ensure_ascii=False))

if __name__=='__main__': main()
