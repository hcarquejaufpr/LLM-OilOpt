#!/usr/bin/env python3
"""Somente lê fontes; escreve derivados nesta pasta. Não executa Flow/solver."""
import csv, hashlib, json, statistics, re, math
from pathlib import Path
from opm.io.ecl import ESmry
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(__file__).resolve().parent
BASE=ROOT/'03_Modelo_Reduzido'
sources=set()
# Manifesto anterior impede aceitar silenciosamente mudança das fontes congeladas.
previous_manifest={r['arquivo']:r['sha256'] for r in csv.DictReader((OUT/'fontes_sha256.csv').open())} if (OUT/'fontes_sha256.csv').exists() else {}
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()
def source(p):
    relative=str(p.relative_to(ROOT))
    if relative in previous_manifest:
        assert digest(p)==previous_manifest[relative], f'Fonte mudou: {relative}'
    sources.add(p); return p
def readcsv(p):
    with source(p).open(newline='') as f: return list(csv.DictReader(f))
def write(name,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
raw=readcsv(ROOT/'04_Egg_Model/resultados_selecionados/modelo-reduzido-01/dataset_cenarios_otimizacao_padronizado.csv')
names=['INJECT3_rate','INJECT6_rate','INJECT7_rate','INJECT8_rate']
valid=[]
for r in raw:
    try: x=[float(r[n]) for n in names];float(r['FOPT_final'])
    except (ValueError,TypeError):continue
    valid.append((r,x))
hinge=[statistics.median(x[i] for r,x in valid) for i in range(4)]
model=json.loads(source(BASE/'fopt_piecewise.json').read_text()); c=model['coeficientes']
opt=json.loads(source(BASE/'resultado_milp_reduzido.json').read_text())
def pred(x):return c[0]+sum(c[i+1]*x[i]+c[i+5]*max(0,x[i]-hinge[i]) for i in range(4))
cal=[]
for r,x in valid:
    k=r['origem']+'/'+r['scenario_id']; f=float(r['FOPT_final']);p=pred(x)
    cal.append(dict(id=k,papel='teste' if int(hashlib.sha256(k.encode()).hexdigest(),16)%5==0 else 'calibracao',**r,FOPT_PWL_recalculado=p,erro_abs_PWL_OPM=abs(p-f),erro_pct_PWL_OPM=100*abs(p-f)/abs(f)))
assert len(raw)==len(valid)==len(cal)==122
assert len({r['id'] for r in cal})==122
assert sum(r['papel']=='calibracao' for r in cal)==model['n_ajuste']==97
assert sum(r['papel']=='teste' for r in cal)==model['n_teste']==25
write('calibracao_teste_fopt.csv',cal)
root=BASE/'OPM_NOVAS_SIMULACOES'
cases=[('otimo','validacao_fisica',root/'EXECUCAO_UBUNTU_MILP_CANDIDATA_001'),('P1','robustez_local',root/'ROBUSTEZ_LOCAL_MILP_001/p1_q3_up_q7_down'),('P2','robustez_local',root/'ROBUSTEZ_LOCAL_MILP_001/p2_q6_down_q8_up'),('P3','robustez_local',root/'ROBUSTEZ_LOCAL_MILP_001/p3_q6_up_q8_down')]
scenarios=[]; wells=[]
for name,role,folder in cases:
    deck=source(folder/'EGG_MODEL_ECL.DATA').read_text()
    keywords=[line.split('--',1)[0].strip() for line in deck.splitlines()]
    assert 'METRIC' in keywords and 'FIELD' not in keywords, f'Unidade inesperada: {folder}'
    schedule=source(folder/'SCHEDULE_NEW.INC').read_text()
    q={m[0]:float(m[1]) for m in re.findall(r"'(INJECT\d+)'\s*'WATER'\s*'OPEN'\s*'RATE'\s*([\d.]+)",schedule)}
    sp=source(folder/'EGG_MODEL_ECL.SMSPEC');source(folder/'EGG_MODEL_ECL.UNSMRY')
    s=ESmry(str(sp));t=list(map(float,s['TIME']));f=float(s['FOPT'][-1]);x=[q[n[:-5]] for n in names];p=pred(x)
    summary={k:float(v) for k,v in (line.split('=') for line in source(folder/'resumo_resultados.txt').read_text().splitlines())}
    row=dict(id=name,papel=role,T_dias=t[-1],FOPT_MILP_fonte=summary['FOPT_MILP'],FOPT_PWL_no_ponto=p,FOPT_OPM=f,erro_abs_PWL_OPM=abs(p-f),erro_pct_PWL_OPM=100*abs(p-f)/abs(f),distancia_abs_previsao_otimo_OPM=abs(opt['FOPT_previsto']-f),FWIT=float(s['FWIT'][-1]),FWPT=float(s['FWPT'][-1]),q_total_solicitada=sum(q.values()),dominio_retangular_valido=all(opt['dominio'][n][0]<=x[i]<=opt['dominio'][n][1] for i,n in enumerate(names)),fonte=str(folder.relative_to(ROOT)))
    for i in range(1,9):
        w=f'INJECT{i}';a=list(map(float,s[f'WWIR:{w}']));b=list(map(float,s[f'WBHP:{w}']))
        wells.append(dict(id=name,papel=role,poco=w,q_solicitada_m3_d=q[w],q_real_final_m3_d=a[-1],q_real_min_amostrada_m3_d=min(a),q_real_media_amostral_m3_d=statistics.mean(a),amostras_abaixo_solicitada=sum(v<q[w]-1e-4 for v in a),WBHP_max_bar=max(b),WBHP_final_bar=b[-1],amostras_ge_419_9bar=sum(v>=419.9 for v in b),amostras=len(t),fonte=str(sp.relative_to(ROOT))))
        row[f'q{i}_solicitada']=q[w];row[f'q{i}_real_final']=a[-1]
    scenarios.append(row)
assert len(scenarios)==4 and len(wells)==32
assert {r['id']:r['papel'] for r in scenarios}=={'otimo':'validacao_fisica','P1':'robustez_local','P2':'robustez_local','P3':'robustez_local'}
assert len({(r['id'],r['poco']) for r in wells})==32
for r in scenarios:
    assert r['T_dias']==3600 and r['dominio_retangular_valido']
    assert math.isclose(r['q_total_solicitada'],636,abs_tol=1e-6)
    assert r['q3_solicitada']>=59.5
    assert all(math.isclose(r[f'q{i}_solicitada'],79.5,abs_tol=1e-6) for i in (1,2,4,5))
    assert math.isclose(r['erro_abs_PWL_OPM'],abs(r['FOPT_PWL_no_ponto']-r['FOPT_OPM']),abs_tol=1e-9)
    assert math.isclose(r['erro_pct_PWL_OPM'],100*r['erro_abs_PWL_OPM']/abs(r['FOPT_OPM']),abs_tol=1e-12)
    for w in (w for w in wells if w['id']==r['id']):
        i=int(w['poco'][6:])
        assert r[f'q{i}_solicitada']==w['q_solicitada_m3_d']
        assert r[f'q{i}_real_final']==w['q_real_final_m3_d']
        assert w['amostras']==120 and w['q_real_min_amostrada_m3_d']<=w['q_real_final_m3_d']
        assert w['WBHP_final_bar']<=w['WBHP_max_bar']
write('validacao_fisica_robustez.csv',scenarios);write('pocos_validacao_fisica_robustez.csv',wells)
manifest=[]
for p in sorted(sources):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    manifest.append(dict(arquivo=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=h.hexdigest()))
write('fontes_sha256.csv',manifest)
test=[r for r in cal if r['papel']=='teste']; yy=[float(r['FOPT_final']) for r in test];mu=statistics.mean(yy)
quality=dict(linhas_raw=len(raw),linhas_validas=len(valid),calibracao=len(cal)-len(test),teste=len(test),chaves_duplicadas=len(cal)-len(set(r['id'] for r in cal)),hinges=hinge,MAE_teste=sum(r['erro_abs_PWL_OPM'] for r in test)/len(test),MAPE_teste=sum(r['erro_pct_PWL_OPM'] for r in test)/len(test),R2_teste_centrado_na_media_teste=1-sum(r['erro_abs_PWL_OPM']**2 for r in test)/sum((y-mu)**2 for y in yy),R2_fonte=model['R2_teste'],cenarios=scenarios)
assert math.isclose(quality['MAE_teste'],model['MAE_FOPT'],abs_tol=1e-8)
for r in manifest:
    assert digest(ROOT/r['arquivo'])==r['sha256'], f'Fonte mudou durante execução: {r["arquivo"]}'
quality['verificacoes_persistentes']='PASS: contagens, hashes anteriores/atuais, papeis, METRIC, dominio, capacidade, erros, MAE e coerencia entre tabelas'
(OUT/'verificacao_dataset.json').write_text(json.dumps(quality,indent=2))
print(json.dumps({k:v for k,v in quality.items() if k!='cenarios'},indent=2))
for r in scenarios:print(r['id'],r['FOPT_PWL_no_ponto'],r['FOPT_OPM'],r['erro_pct_PWL_OPM'])
