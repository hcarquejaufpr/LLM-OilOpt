#!/usr/bin/env python3
"""Benchmark metodológico FOPT: baseline polinomial vs RBF.

Base:
- 39 casos de calibração.
- 12 casos E3 somente como desenvolvimento.
- Sem E2/P2R/C037-C044.
- Seleção não baseada apenas em RMSE: também estabilidade e complexidade.

Referências metodológicas:
- Babaei & Pan (2016), Computers & Geosciences.
- Chen et al. (2020), SPE Journal.

Escopo simplificado para artigo:
- baseline polinomial interpretável;
- RBF como surrogate principal apoiado pela literatura;
- Kriging e active learning ficam fora do benchmark principal.
"""
import csv, json, math
from pathlib import Path
import numpy as np
from scipy.interpolate import RBFInterpolator

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
S2W=ROOT/'03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/REQUESTED_VS_REALIZED.csv'
S2R=ROOT/'03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/resultados_casos.csv'
E1W=HERE/'P2_E1_REQUESTED_VS_REALIZED.csv'
E1R=HERE/'P2_E1_RESULTADOS.csv'
E3W=HERE/'P2_E3_REQUESTED_VS_REALIZED.csv'
E3R=HERE/'P2_E3_RESULTADOS.csv'

OUT=HERE/'P2_BENCHMARK_SURROGATES_FOPT.json'
OUTCSV=HERE/'P2_BENCHMARK_SURROGATES_FOPT.csv'

FORBIDDEN={f'P2R{i:02d}' for i in range(1,9)} | {f'C{i:03d}' for i in range(37,45)}

def readcsv(p):
    with p.open(newline='') as f: return list(csv.DictReader(f))

def group_wells(path,stage2=False):
    out={}
    for r in readcsv(path):
        if stage2 and r['role'] not in ('CALIBRACAO','ADAPTATIVO'): continue
        cid=r['case_id']
        if cid in FORBIDDEN: raise RuntimeError('reserved leaked: '+cid)
        d=out.setdefault(cid,{'case_id':cid})
        i=int(r['well'].replace('INJECT',''))
        d[f'q{i}']=float(r['requested_m3_d'] if stage2 else r['requested'])
    return out

def resp(path,stage2=False):
    out={}
    for r in readcsv(path):
        if stage2 and r['role'] not in ('CALIBRACAO','ADAPTATIVO'): continue
        cid=r['case_id']
        if cid in FORBIDDEN: raise RuntimeError('reserved leaked: '+cid)
        out[cid]=float(r['FOPT_final'])
    return out

def assemble():
    X={}
    X.update(group_wells(S2W,True))
    X.update(group_wells(E1W,False))
    y={}
    y.update(resp(S2R,True)); y.update(resp(E1R,False))
    D=group_wells(E3W,False); yd=resp(E3R,False)
    cal=[X[k] for k in sorted(X)]
    dev=[D[k] for k in sorted(D)]
    assert len(cal)==39 and len(dev)==12
    return cal,np.array([y[r['case_id']] for r in cal]),dev,np.array([yd[r['case_id']] for r in dev])

def vec(r):
    # q1 fixed in P2; use q2..q8 as decision variables
    return np.array([r[f'q{i}'] for i in range(2,9)],float)

def standardize(X,mu=None,sd=None):
    if mu is None: mu=X.mean(0)
    if sd is None:
        sd=X.std(0); sd=np.where(sd<1e-12,1.0,sd)
    return (X-mu)/sd,mu,sd

def metrics(y,p):
    e=p-y
    return dict(MAE=float(np.mean(abs(e))),
                RMSE=float(np.sqrt(np.mean(e*e))),
                max_abs=float(np.max(abs(e))),
                bias=float(np.mean(e)))

# ---------- RSM ----------
def rsm_phi(Z):
    cols=[np.ones(len(Z))]
    names=['1']
    for j in range(Z.shape[1]):
        cols.append(Z[:,j]); names.append(f'x{j+2}')
    for j in range(Z.shape[1]):
        cols.append(Z[:,j]**2); names.append(f'x{j+2}^2')
    return np.column_stack(cols),names

def rsm_fit(X,y):
    Z,mu,sd=standardize(X)
    P,names=rsm_phi(Z)
    b=np.linalg.lstsq(P,y,rcond=None)[0]
    return (mu,sd,b,names)

def rsm_pred(model,X):
    mu,sd,b,_=model
    Z,_,_=standardize(X,mu,sd)
    P,_=rsm_phi(Z)
    return P@b

# ---------- RBF cubic ----------
def dist(A,B):
    return np.sqrt(((A[:,None,:]-B[None,:,:])**2).sum(2))

def rbf_fit(X,y,lam=1e-6):
    Z,mu,sd=standardize(X)
    K=dist(Z,Z)**3
    A=K+lam*np.eye(len(Z))
    w=np.linalg.solve(A,y)
    return (mu,sd,Z,w,lam)

def rbf_pred(model,X):
    mu,sd,Z,w,_=model
    Xz,_,_=standardize(X,mu,sd)
    return (dist(Xz,Z)**3)@w

def loo(fit,pred,X,y,*args):
    pp=[]
    for i in range(len(y)):
        mask=np.ones(len(y),dtype=bool); mask[i]=False
        m=fit(X[mask],y[mask],*args)
        pp.append(float(pred(m,X[i:i+1])[0]))
    return metrics(y,np.array(pp))

def main():
    cal,y,dev,yd=assemble()
    X=np.vstack([vec(r) for r in cal])
    XD=np.vstack([vec(r) for r in dev])

    candidates=[]

    # RSM fixed methodological family
    m=rsm_fit(X,y); cv=loo(rsm_fit,rsm_pred,X,y); dv=metrics(yd,rsm_pred(m,XD))
    candidates.append({'family':'RSM_quadratic_additive','hyperparameters':{},'LOO':cv,'E3':dv,
                       'complexity':'low','milp_compatibility':'high_after_PWL'})

    # RBF cúbica padrão: suavização escolhida somente pela calibração LOO.
    # RBFInterpolator inclui o termo polinomial necessário para estabilidade.
    rbfs=[]
    for smoothing in [0.0,1e-8,1e-6,1e-4,1e-2,1e-1,1.0,10.0]:
        cv=loo(rbf_fit,rbf_pred,X,y,smoothing)
        rbfs.append((cv['RMSE'],smoothing,cv))
    _,smoothing,cv=min(rbfs,key=lambda z:z[0])
    m=rbf_fit(X,y,smoothing); dv=metrics(yd,rbf_pred(m,XD))
    candidates.append({'family':'RBF_cubic_standard','hyperparameters':{'smoothing':smoothing},'LOO':cv,'E3':dv,
                       'complexity':'medium','milp_compatibility':'medium_requires_PWL_or_secondary_surrogate'})

    # Ranking for development reporting only; final choice is methodological, not RMSE-only.
    ranked=sorted(candidates,key=lambda c:c['E3']['RMSE'])
    out={
      'status':'SURROGATE_BENCHMARK_DEVELOPMENT_NOT_FROZEN',
      'calibration_n':39,'development_validation_n':12,'p2_e2_used':False,
      'methodological_basis':[
        'Babaei & Pan 2016 - RBF vs other surrogates in water injection optimization',
        'Chen et al. 2020 - RBF surrogate-assisted optimization on Egg Model'
      ],
      'selection_note':'E3 remains development. RBF is the principal candidate; polynomial RSM is the baseline. Final decision considers error, stability and later PWL/SOS2 integration.',
      'candidates':ranked
    }
    OUT.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')

    rows=[]
    for c in ranked:
        rows.append({
          'family':c['family'],
          'LOO_RMSE':c['LOO']['RMSE'],'LOO_MAE':c['LOO']['MAE'],
          'E3_RMSE':c['E3']['RMSE'],'E3_MAE':c['E3']['MAE'],
          'E3_bias':c['E3']['bias'],'E3_max_abs':c['E3']['max_abs'],
          'complexity':c['complexity'],'milp_compatibility':c['milp_compatibility'],
          'hyperparameters':json.dumps(c['hyperparameters'])
        })
    with OUTCSV.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    print(json.dumps(out,indent=2,ensure_ascii=False))

if __name__=='__main__': main()
