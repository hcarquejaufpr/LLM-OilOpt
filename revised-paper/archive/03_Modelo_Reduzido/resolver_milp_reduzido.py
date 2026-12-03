#!/usr/bin/env python3
"""Resolve a aproximação PWL concava de FOPT no domínio OPM observado."""
import csv, json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

root=Path('${PROJECT_ROOT}')
data=root/'04_Egg_Model/resultados_selecionados/modelo-reduzido-01/dataset_cenarios_otimizacao_padronizado.csv'
coeff=json.loads((root/'03_Modelo_Reduzido/fopt_piecewise.json').read_text())['coeficientes']
names=['INJECT3_rate','INJECT6_rate','INJECT7_rate','INJECT8_rate']
rows=[]
for r in csv.DictReader(data.open()):
    try: rows.append([float(r[n]) for n in names])
    except: pass
x=np.array(rows); lower=x.min(0); upper=x.max(0); hinge=np.median(x,0)
# vars q[0:4], z[0:4], with z=max(0,q-hinge) because its objective coefficients are negative
beta=np.array(coeff[1:5]); gamma=np.array(coeff[5:9]); intercept=coeff[0]
c=np.r_[-beta,-gamma]
A=np.zeros((5,8)); b=np.zeros(5); A[0,:4]=1; b[0]=318.0
for i in range(4): A[i+1,i]=1; A[i+1,4+i]=-1; b[i+1]=hinge[i]
bounds=list(zip(lower,upper))+[(0,None)]*4
result=linprog(c,A_ub=A,b_ub=b,bounds=bounds,method='highs')
if not result.success: raise RuntimeError(result.message)
q=result.x[:4]; pred=intercept+beta@q+gamma@result.x[4:]
output={'solver':'SciPy 1.18.1 / HiGHS 1.15.1','status':result.message,'T_dias':3600,'Q_inj_max':636.0,'q_fixos':{'INJECT1':79.5,'INJECT2':79.5,'INJECT4':79.5,'INJECT5':79.5},'q_otimos':dict(zip(['INJECT3','INJECT6','INJECT7','INJECT8'],map(float,q))),'FOPT_previsto':float(pred),'dominio':{n:[float(lower[i]),float(upper[i])] for i,n in enumerate(names)}}
(root/'03_Modelo_Reduzido/resultado_milp_reduzido.json').write_text(json.dumps(output,indent=2))
