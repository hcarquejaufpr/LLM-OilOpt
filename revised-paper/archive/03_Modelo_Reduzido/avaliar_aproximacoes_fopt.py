#!/usr/bin/env python3
"""Compara aproximações simples de FOPT a partir dos cenários OPM."""
import argparse, csv, hashlib, json
from pathlib import Path
import numpy as np

source=Path('${PROJECT_ROOT}/04_Egg_Model/resultados_selecionados/modelo-reduzido-01/dataset_cenarios_otimizacao_padronizado.csv')
out=Path('${PROJECT_ROOT}/03_Modelo_Reduzido')
features=['INJECT3_rate','INJECT6_rate','INJECT7_rate','INJECT8_rate']
rows=[]
for r in csv.DictReader(source.open()):
    try: rows.append(([float(r[x]) for x in features],float(r['FOPT_final']),r['origem']+'/'+r['scenario_id']))
    except (ValueError,TypeError): pass
x=np.array([r[0] for r in rows]); y=np.array([r[1] for r in rows]); test=np.array([int(hashlib.sha256(r[2].encode()).hexdigest(),16)%5==0 for r in rows]); train=~test
def report(name, design):
    z=design(x); coeff=np.linalg.lstsq(z[train],y[train],rcond=None)[0]; prediction=z@test if False else z@coeff
    e=prediction[test]-y[test]; baseline=np.mean(y[train]); r2=1-np.sum(e*e)/np.sum((y[test]-baseline)**2)
    return {'modelo':name,'n_ajuste':int(train.sum()),'n_teste':int(test.sum()),'MAE_FOPT':float(np.mean(abs(e))),'RMSE_FOPT':float(np.sqrt(np.mean(e*e))),'R2_teste':float(r2),'coeficientes':coeff.tolist()}
linear=lambda a:np.c_[np.ones(len(a)),a]
quadratic=lambda a:np.c_[np.ones(len(a)),a,a*a]
piecewise=lambda a:np.c_[np.ones(len(a)),a,np.maximum(0,a-np.median(x,axis=0))]
models={'linear':('reta simples',linear),'quadratic':('curvatura simples',quadratic),'piecewise':('reta por partes com um ponto de mudança por vazão',piecewise)}
parser=argparse.ArgumentParser(); parser.add_argument('kind',choices=models); kind=parser.parse_args().kind
name,design=models[kind]; result=report(name,design); result['faixas_observadas']={features[i]:[float(x[:,i].min()),float(x[:,i].max())] for i in range(4)}
(out/f'fopt_{kind}.json').write_text(json.dumps(result,indent=2))
