#!/usr/bin/env python3
import csv, json, math
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
PRED=HERE/'P2_DERATING_TOTAL_E3_CASOS.csv'
E3=HERE/'P2_E3_RESULTADOS.csv'
S2=HERE.parents[1]/'03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/resultados_casos.csv'
E1=HERE/'P2_E1_RESULTADOS.csv'
WELLS_S2=HERE.parents[1]/'03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/REQUESTED_VS_REALIZED.csv'
WELLS_E1=HERE/'P2_E1_REQUESTED_VS_REALIZED.csv'

BASELINE_RMSE=7782.234941143525

def readcsv(p):
    with p.open(newline='') as f:
        return list(csv.DictReader(f))

def qreal_from_wells(path, stage2=False):
    out={}
    for r in readcsv(path):
        if stage2 and r['role'] not in ('CALIBRACAO','ADAPTATIVO'):
            continue
        cid=r['case_id']
        val=float(r['realized_mean_m3_d'] if stage2 else r['realized_mean'])
        out[cid]=out.get(cid,0.0)+val
    return out

def metrics(y,p):
    e=np.asarray(p)-np.asarray(y)
    return {
        'MAE':float(np.mean(np.abs(e))),
        'RMSE':float(np.sqrt(np.mean(e*e))),
        'max_abs':float(np.max(np.abs(e))),
        'bias':float(np.mean(e)),
    }

def main():
    # 39 calibration cases only
    qreal={}
    qreal.update(qreal_from_wells(WELLS_S2,True))
    qreal.update(qreal_from_wells(WELLS_E1,False))

    fwit={}
    for r in readcsv(S2):
        if r['role'] in ('CALIBRACAO','ADAPTATIVO'):
            fwit[r['case_id']]=float(r['FWIT_final'])
    for r in readcsv(E1):
        fwit[r['case_id']]=float(r['FWIT_final'])

    ids=sorted(set(qreal)&set(fwit))
    assert len(ids)==39, len(ids)
    X=np.asarray([[1.0,qreal[i]] for i in ids])
    y=np.asarray([fwit[i] for i in ids])
    beta=np.linalg.lstsq(X,y,rcond=None)[0]

    predq={r['case_id']:float(r['Qreal_pred']) for r in readcsv(PRED)}
    e3={r['case_id']:r for r in readcsv(E3)}
    ids3=sorted(e3)
    assert len(ids3)==12

    actual=[float(e3[i]['FWIT_final']) for i in ids3]
    fixed=[3600.0*predq[i] for i in ids3]
    calibrated=[float(beta[0]+beta[1]*predq[i]) for i in ids3]

    mf=metrics(actual,fixed)
    mc=metrics(actual,calibrated)
    winner='physics_3600' if mf['RMSE'] <= mc['RMSE'] else 'calibrated_linear'
    best=mf if winner=='physics_3600' else mc

    rows=[]
    for k,i in enumerate(ids3):
        rows.append({
            'case_id':i,
            'FWIT_OPM':actual[k],
            'Qreal_pred':predq[i],
            'FWIT_pred_physics_3600':fixed[k],
            'FWIT_pred_calibrated_linear':calibrated[k],
            'error_best':(fixed[k] if winner=='physics_3600' else calibrated[k])-actual[k],
        })
    with (HERE/'P2_FWIT_END_TO_END_E3_CASOS.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    result={
        'status':'FWIT_END_TO_END_DEVELOPMENT_EVALUATED_NOT_FROZEN',
        'calibration_n':39,
        'development_validation_n':12,
        'p2_e2_used':False,
        'calibrated_relation':{'intercept':float(beta[0]),'slope':float(beta[1])},
        'physics_3600':mf,
        'calibrated_linear':mc,
        'selected_development_candidate':winner,
        'selected_metrics':best,
        'old_direct_baseline_RMSE':BASELINE_RMSE,
        'improvement_vs_old_baseline_pct':100.0*(BASELINE_RMSE-best['RMSE'])/BASELINE_RMSE,
        'beats_old_direct_baseline':best['RMSE'] < BASELINE_RMSE,
        'note':'E3 is development only; no E4 opened and no model frozen.'
    }
    (HERE/'P2_FWIT_END_TO_END_RESULTADO.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(result,indent=2,ensure_ascii=False))

if __name__=='__main__':
    main()
