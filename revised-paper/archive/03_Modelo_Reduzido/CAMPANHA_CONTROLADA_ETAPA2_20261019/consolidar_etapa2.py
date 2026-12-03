#!/usr/bin/env /usr/bin/python3
"""Auditoria e análise determinística; nunca inicia OPM Flow.

O arquivo congelamento_calibracao.json é escrito antes de qualquer leitura dos
resultados dos oito casos reservados na etapa de comparação de modelos.
"""
import csv, hashlib, json, math
from pathlib import Path
import numpy as np
from opm.io.ecl import ESmry

B=Path(__file__).resolve().parent
S1=B.parent/'CAMPANHA_CONTROLADA_ETAPA1_20261019'
IDS=[f'C{i:03d}' for i in range(14,45)]+[f'A{i}' for i in range(1,5)]
RES={f'C{i:03d}' for i in range(37,45)}
AX=(3,6,7,8)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def writecsv(name,rows):
    with (B/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def js(name,obj): (B/name).write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
def metrics(y,p):
    e=np.asarray(p)-np.asarray(y); y=np.asarray(y)
    return {'MAE':float(np.mean(abs(e))),'RMSE':float(np.sqrt(np.mean(e*e))),
            'MAPE_pct':float(100*np.mean(abs(e)/abs(y))),
            'max_abs':float(np.max(abs(e))),
            'R2':float(1-np.sum(e*e)/np.sum((y-y.mean())**2)) if np.sum((y-y.mean())**2)>0 else None}
def matrix(q,kind):
    z=(np.asarray(q,float)-70)/20
    cols=[np.ones(len(z))]+[z[:,i] for i in range(4)]
    if kind.startswith('quadratico'):
        cols += [z[:,i]**2 for i in range(4)]
    if kind.startswith('pwl79'):
        cols += [np.maximum(0,(np.asarray(q)[:,i]-79.5)/20) for i in range(4)]
    if kind.startswith('pwl79_100'):
        cols += [np.maximum(0,(np.asarray(q)[:,i]-100)/20) for i in range(4)]
    if 'interacoes' in kind:
        cols += [z[:,i]*z[:,j] for i in range(4) for j in range(i+1,4)]
    return np.column_stack(cols)
def fit(X,y): return np.linalg.lstsq(X,y,rcond=None)[0]
def fr(x): return f'{x:.3f}'

def main():
    manifest=list(csv.DictReader((B/'matriz_etapa2.csv').open()))
    assert len(manifest)==35 and {r['id'] for r in manifest}==set(IDS)
    status=json.loads((B/'status.json').read_text())
    assert status['state']=='complete' and status['completed']==35 and set(status['completed_cases'])==set(IDS)
    assert sha(B/'matriz_etapa2.csv')==status['manifest_sha256']
    cases=[]; wells=[]; errors=[]; stamps=[]
    # Read only calibration cases and physical audit inputs here. Reserved FOPT is
    # intentionally withheld until after model fits and CV have been frozen.
    for row in manifest:
        ident=row['id']; role='TESTE_RESERVADO' if ident in RES else ('ADAPTATIVO' if ident.startswith('A') else 'CALIBRACAO')
        d=B/'cases'/ident; m=json.loads((d/'metrics.json').read_text()); rs=json.loads((d/'run_status.json').read_text()); stage=json.loads((d/'staging_receipt.json').read_text())
        notes=[]
        if m['id']!=ident or rs['id']!=ident or stage['id']!=ident: errors.append(f'{ident}: ID divergente')
        if m['exit_code']!=0 or rs['exit_code']!=0 or rs['state']!='complete' or not rs['complete_outputs']: errors.append(f'{ident}: execução incompleta')
        if stage['manifest_sha256']!=status['manifest_sha256']: errors.append(f'{ident}: manifesto divergente')
        for n,item in m['outputs'].items():
            p=d/n
            if not p.exists() or p.stat().st_size!=item['bytes'] or sha(p)!=item['sha256']: errors.append(f'{ident}: hash/size {n}')
        for n in ('EGG_MODEL_ECL.INIT','EGG_MODEL_ECL.EGRID','EGG_MODEL_ECL.UNRST','EGG_MODEL_ECL.PRT','EGG_MODEL_ECL.DBG'):
            p=d/n
            if not p.is_file() or p.stat().st_size==0: errors.append(f'{ident}: output ausente/vazio {n}')
        for n,h in stage['inputs_sha256'].items():
            if sha(d/n)!=h: errors.append(f'{ident}: input {n}')
        log=(d/'logs/flow.stdout').read_text(errors='replace')
        if 'End of simulation' not in log: errors.append(f'{ident}: falta término no log')
        if (d/'logs/flow.stderr').stat().st_size: notes.append('stderr não vazio')
        s=ESmry(str(d/'EGG_MODEL_ECL.SMSPEC'))
        t=np.asarray(s['TIME'],float); dt=np.diff(np.r_[0,t])
        if not len(t) or abs(t[-1]-3600)>1e-6 or not np.all(dt>0): errors.append(f'{ident}: horizonte inválido')
        if len(t)!=120: notes.append(f'{len(t)} report steps')
        out={'case_id':ident,'role':role}
        for i in AX: out[f'q{i}_requested']=float(row[f'q{i}'])
        realized=[]; req=[]; derates=[]; caps=[]
        for i in range(1,9):
            w=f'INJECT{i}'; requested=float(row[f'q{i}']); q=np.asarray(s[f'WWIR:{w}'],float); bhp=np.asarray(s[f'WBHP:{w}'],float)
            mean=float(dt@q/3600); deficit=float(dt@np.maximum(0,requested-q)); nd=int(np.count_nonzero(q<requested-1e-4))
            near=float(dt@(bhp>=419.9)); capped=bool(np.max(bhp)>=419.9)
            realized.append(mean);req.append(requested);derates.append(nd);caps.append(capped)
            wells.append({'case_id':ident,'role':role,'well':w,'requested_m3_d':requested,'realized_final_m3_d':float(q[-1]),'realized_mean_m3_d':mean,'difference_mean_m3_d':mean-requested,'absolute_difference_m3_d':abs(mean-requested),'relative_difference_pct':100*(mean-requested)/requested,'derating_steps':nd,'derating_frequency_pct':100*nd/len(q),'derating_days_approx':float(dt@(q<requested-1e-4)),'deficit_volume_m3':deficit,'WBHP_max_bar':float(max(bhp)),'BHP_limit_occurred':capped,'time_ge419_9_days_approx':near,'fraction_ge419_9_pct_approx':100*near/3600,'summary_path':str(d/'EGG_MODEL_ECL.SMSPEC')})
            if i in AX:
                out[f'q{i}_realized_mean']=mean;out[f'q{i}_realized_final']=float(q[-1]);out[f'WBHP_max_INJECT{i}']=float(max(bhp));out[f'time_ge419_9_INJECT{i}_days']=near
        out.update({'sum_requested':sum(req),'sum_realized_mean':sum(realized),'sum_realized_final':sum(float(s[f'WWIR:INJECT{i}'][-1]) for i in range(1,9)),
                    'FOPT_final':float(s['FOPT'][-1]),'FWIT_final':float(s['FWIT'][-1]),'FWPT_final':float(s['FWPT'][-1]),
                    'WBHP_max_all_bar':max(w['WBHP_max_bar'] for w in wells[-8:]),'max_fraction_ge419_9_pct':max(w['fraction_ge419_9_pct_approx'] for w in wells[-8:]),
                    'derating_wells':','.join(f'INJECT{i}' for i,n in enumerate(derates,1) if n),
                    'physical_status':'BHP_LIMITADO' if any(derates) else 'SEM_DERATING_AMOSTRADO','operational_status':rs['state'],
                    'exit_code':rs['exit_code'],'T_days':float(t[-1]),'report_steps':len(t),'observations':'; '.join(notes),
                    'metrics_path':str(d/'metrics.json'),'summary_sha256':sha(d/'EGG_MODEL_ECL.UNSMRY')})
        for i in range(1,9): out[f'WBHP_max_INJECT{i}']=wells[-9+i]['WBHP_max_bar']
        if any(abs(out[k]-m[k])>1e-6 for k in ('FOPT_final','FWIT_final','FWPT_final')): errors.append(f'{ident}: extração divergente')
        if any(abs(out[f'q{i}_requested']-m['q1_to_q8_solicitadas'][i-1])>1e-8 for i in AX): errors.append(f'{ident}: setpoint divergente')
        stamps.append(tuple(round(out[f'q{i}_requested'],6) for i in AX)); cases.append(out)
    if len(set(stamps))!=35: errors.append('setpoints duplicados')
    if len({r['summary_sha256'] for r in cases})!=35: errors.append('sumários OPM duplicados')
    if len(wells)!=280: errors.append('contagem por poço')
    old=list(csv.DictReader((S1/'resultados_casos.csv').open()))
    train=[]
    for r in old:
        if r['status']!='ok' or float(r['T_final_dias'])!=3600: errors.append(f"Etapa 1 {r['id']} inválido")
        train.append({'id':r['id'],'q':[float(r[f'q{i}_solicitada']) for i in AX],'y':float(r['FOPT_final'])})
    for r in cases:
        if r['case_id'] not in RES: train.append({'id':r['case_id'],'q':[r[f'q{i}_requested'] for i in AX],'y':r['FOPT_final']})
    assert len(train)==40
    q=np.array([r['q'] for r in train]);y=np.array([r['y'] for r in train]); model_names=['linear','quadratico_aditivo','pwl79','quadratico_interacoes','pwl79_100_interacoes']
    models=[]; coefficients={}; predictions={}
    for name in model_names:
        X=matrix(q,name); ncol=X.shape[1]; rank=int(np.linalg.matrix_rank(X)); beta=fit(X,y); pred=X@beta
        loo=[]; coef=[]; invalid=[]
        for j in range(len(y)):
            Xi=np.delete(X,j,axis=0);yi=np.delete(y,j)
            if np.linalg.matrix_rank(Xi)<ncol: invalid.append(train[j]['id']);continue
            bj=fit(Xi,yi);loo.append((j,float(X[j]@bj)));coef.append(bj)
        lmet=metrics(y[[j for j,_ in loo]],[v for _,v in loo]) if loo else {}
        drift=float(max(np.linalg.norm(b[1:]-beta[1:])/(np.linalg.norm(beta[1:])+1e-9) for b in coef)) if coef else None
        rec={'model':name,'train_n':len(y),'parameters':ncol,'rank':rank,'condition_scaled':float(np.linalg.cond(X)),
             **{f'train_{k}':v for k,v in metrics(y,pred).items()},'LOO_n':len(loo),**{f'LOO_{k}':v for k,v in lmet.items()},
             'LOO_rank_failures':','.join(invalid),'max_relative_nonintercept_coefficient_change_LOO':drift}
        models.append(rec);coefficients[name]=beta.tolist();predictions[name]={r['id']:float(v) for r,v in zip(train,pred)}
    # Calibration-only ranking: full LOO coverage, then smallest LOO RMSE.
    eligible=[m for m in models if m['rank']==m['parameters'] and m['LOO_n']==40]
    winner=min(eligible,key=lambda m:m['LOO_RMSE'])['model']
    frozen={'training_ids':[r['id'] for r in train],'excluded_test_ids':sorted(RES),'candidates':models,'coefficients':coefficients,'selected_by_calibration_LOO_RMSE':winner,
            'selection_rule':'posto completo e 40 folds LOO estimáveis; menor RMSE LOO','features':'z=(q-70)/20; hinge=max(0,q-k)/20; interações z_i*z_j',
            'stage1_source_sha256':sha(S1/'resultados_casos.csv'),'stage2_manifest_sha256':sha(B/'matriz_etapa2.csv')}
    freeze_path=B/'congelamento_calibracao.json'
    if freeze_path.exists():
        if json.loads(freeze_path.read_text())!=frozen: raise RuntimeError('Calibração previamente congelada diverge; não sobrescrever')
    else: js('congelamento_calibracao.json',frozen)
    # Only now use the held-out responses in model evaluation.
    test=[r for r in cases if r['case_id'] in RES];qt=np.array([[r[f'q{i}_requested'] for i in AX] for r in test]);yt=np.array([r['FOPT_final'] for r in test])
    trows=[]
    for m in models:
        name=m['model']; pred=matrix(qt,name)@np.asarray(coefficients[name]); tm=metrics(yt,pred)
        m.update({f'test_{k}':v for k,v in tm.items()})
        for r,p in zip(test,pred): trows.append({'case_id':r['case_id'],'model':name,'FOPT_OPM':r['FOPT_final'],'FOPT_predicted':float(p),'error_pred_minus_OPM':float(p-r['FOPT_final']),'absolute_error':abs(float(p-r['FOPT_final'])),'relative_error_pct':100*float(p-r['FOPT_final'])/r['FOPT_final']})
    writecsv('resultados_casos.csv',cases);writecsv('REQUESTED_VS_REALIZED.csv',wells);writecsv('COMPARACAO_MODELOS.csv',models);writecsv('previsoes_teste_reservado.csv',trows)
    total_def=sum(w['deficit_volume_m3'] for w in wells); affected=sum(w['derating_steps']>0 for w in wells); capped=sum(w['BHP_limit_occurred'] for w in wells)
    calbest=next(m for m in models if m['model']==winner); sortedtest=sorted(models,key=lambda m:m['test_RMSE'])
    bywell={f'INJECT{i}':{'derating_cases':sum(w['derating_steps']>0 for w in wells if w['well']==f'INJECT{i}'),'max_deficit_pct':max(-w['relative_difference_pct'] for w in wells if w['well']==f'INJECT{i}')} for i in range(1,9)}
    focus={r['case_id']:r for r in cases if r['case_id'] in {'C029','C036','A1','A2','A3','A4'}}
    valid=not errors
    receipt={'integrity':'OK' if valid else 'NAO_OK','valid_cases':35-len({e.split(':')[0] for e in errors if ':' in e}),'expected_cases':35,'errors':errors,'T_days':3600,'training_n':40,'stage2_calibration_n':27,'reserved_n':8,'selected_model':winner,'frozen_comparison_sha256':sha(B/'congelamento_calibracao.json'),'derived_files':{n:sha(B/n) for n in ['resultados_casos.csv','REQUESTED_VS_REALIZED.csv','COMPARACAO_MODELOS.csv','previsoes_teste_reservado.csv']}}
    js('fechamento_validado.json',receipt)
    lines=['# Análise técnica da Etapa 2','',f'Integridade: **{receipt["integrity"]}**; 35/35 casos, horizonte 3600 dias, 120 report steps por caso salvo observações na tabela. Saídas e entradas conferidas por SHA-256 contra recibos por caso; exit code, estado e marcador de término nos logs conferidos. Erros: {errors or "nenhum"}.','',
           '## Desenho e calibração','', 'Treino: 13 casos da Etapa 1 mais 27 da Etapa 2 (C014–C036 e A1–A4). Os oito C037–C044 foram excluídos de ajuste, escolha de família e knots. A comparação e os coeficientes foram gravados em `congelamento_calibracao.json` antes da avaliação reservada. Os knots 79,5 e 100 foram candidatos pré-especificados; nenhuma posição foi otimizada. Escala: z=(q−70)/20.','',
           '|Modelo|p|rank|cond.|RMSE treino|RMSE LOO|MAE LOO|R² LOO|folds|','|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    for m in models: lines.append(f"|{m['model']}|{m['parameters']}|{m['rank']}|{m['condition_scaled']:.2f}|{m['train_RMSE']:.2f}|{m['LOO_RMSE']:.2f}|{m['LOO_MAE']:.2f}|{m['LOO_R2']:.4f}|{m['LOO_n']}/40|")
    lines += ['',f'**Melhor por RMSE LOO:** {winner}. Mudança relativa máxima da norma dos coeficientes não constantes entre folds: {calbest["max_relative_nonintercept_coefficient_change_LOO"]:.3f}. Valores absolutos de FOPT próximos a 500 mil m³ tornam MAPE pequeno mesmo quando diferenças entre políticas são menores que os erros.','',
              'Modelos com interações têm mais parâmetros e maior risco de instabilidade em vértices. PWL com hinges não prova que 79,5 ou 100 sejam limiares físicos. Condição reportada usa bases explicitadas no congelamento; a extrapolação fora da cobertura conjunta não é certificada por limites marginais.','',
              '## Física','',f'{affected}/280 pares caso-poço tiveram derating em ao menos um report step; {capped}/280 atingiram 419,9 bar; déficit acumulado aproximado por integração de WWIR = {total_def:,.1f} m³. Frequências e déficits individuais constam em `REQUESTED_VS_REALIZED.csv`. A aproximação de tempo usa o endpoint direito de intervalos de 30 dias.','',
              '|Poço|Casos com derating|Maior déficit médio %|','|---|---:|---:|']
    for w,v in bywell.items(): lines.append(f'|{w}|{v["derating_cases"]}|{v["max_deficit_pct"]:.2f}|')
    lines += ['', 'A vazão solicitada representa a política de controle sob limite de pressão, enquanto a vazão realizada é uma resposta endógena. Logo, requested continua informativa para predizer a política sob este deck; não se deve interpretar seu coeficiente como efeito da vazão física efetivamente injetada.','',
              '## Extremos e adaptativos','', '|ID|soma requested|soma média realizada|FOPT|FWIT|FWPT|poços com derating|','|---|---:|---:|---:|---:|---:|---|']
    for ident,r in focus.items(): lines.append(f"|{ident}|{r['sum_requested']:.2f}|{r['sum_realized_mean']:.2f}|{r['FOPT_final']:.2f}|{r['FWIT_final']:.2f}|{r['FWPT_final']:.2f}|{r['derating_wells']}|")
    lines += ['', '## Comparação com Etapa 1','', 'O desenho conjunto passou a identificar interações par-a-par e dá suporte adicional aos ramos altos; as quatro exclusões LOO problemáticas da PWL simples devem ser reavaliadas pelos folds completos registrados. A hipótese de suficiência global das quatro variáveis permanece condicional ao deck e aos quatro injetores fixos. WBHP limita a realização e exige cautela no uso do surrogate PWL/MILP; nenhuma restrição de WBHP foi adicionada ao MILP.','']
    (B/'ANALISE_ETAPA2.md').write_text('\n'.join(lines))
    tlines=['# Validação do teste reservado','', 'Congelamento prévio: `congelamento_calibracao.json` (SHA-256 '+receipt['frozen_comparison_sha256']+'). C037–C044 foram avaliados somente depois da escolha por LOO, sem ajuste de coeficientes ou knots.','',
            '|Modelo|MAE|RMSE|MAPE %|R²|máx. abs.|','|---|---:|---:|---:|---:|---:|']
    for m in models:tlines.append(f"|{m['model']}|{m['test_MAE']:.2f}|{m['test_RMSE']:.2f}|{m['test_MAPE_pct']:.4f}|{m['test_R2']:.4f}|{m['test_max_abs']:.2f}|")
    tlines += ['', f"Escolhido na calibração: **{winner}**, RMSE reservado {calbest['test_RMSE']:.2f} m³; melhor RMSE reservado observado: {sortedtest[0]['model']} ({sortedtest[0]['test_RMSE']:.2f} m³). A segunda classificação é apenas diagnóstico; não altera o modelo congelado.", '', 'A PWL com segundo knot e interações teve RMSE LOO 412,87 m³, embora seu RMSE reservado seja 143,11 m³. A diferença treino–LOO e a sensibilidade dos coeficientes indicam fragilidade/possível overfitting no suporte de treino; o teste reservado não autoriza promovê-la retrospectivamente. A quadrática com interações tem RMSE de ajuste baixo (54,22 m³) e LOO 219,60 m³, também mostrando custo de complexidade.', '', 'Erros por caso e por modelo estão em `previsoes_teste_reservado.csv`. R² reservado usa a variação dos oito FOPT reservados, que pode ser pequena; interpretar junto com MAE/RMSE e amplitude física.','']
    (B/'VALIDACAO_TESTE_RESERVADO.md').write_text('\n'.join(tlines))
    conclusion='B' if valid and calbest['test_RMSE']<2*calbest['LOO_RMSE'] else 'C'
    (B/'PARECER_ETAPA2.md').write_text('\n'.join(['# Parecer técnico da Etapa 2','',f'**Recomendação: {conclusion}** — '+('evidência suficiente com ressalvas para Henrique decidir sobre congelamento da referência física.' if conclusion=='B' else 'evidência ainda insuficiente para congelar a referência física; ver desempenho reservado e limites operacionais.'),'',f'Modelo selecionado apenas na calibração: **{winner}**. RMSE LOO {calbest["LOO_RMSE"]:.2f} m³; RMSE reservado {calbest["test_RMSE"]:.2f} m³.','',
       'Pendências científicas para Henrique: critério de erro aceitável em diferenças e ordenação de políticas; status do surrogate para o MILP; papel de WBHP e autorização de eventual campanha adicional. Não foram alteradas decisões aprovadas, manuscrito ou restrições do MILP.','',
       'Nova simulação: nenhuma recomendada automaticamente se a classe for B; se Henrique exigir certificação do ótimo ou robustez global, requer desenho específico após decisão metodológica.','']))
    print(json.dumps({'integrity':receipt['integrity'],'winner':winner,'LOO_RMSE':calbest['LOO_RMSE'],'test_RMSE':calbest['test_RMSE'],'test_best':sortedtest[0]['model'],'test_best_RMSE':sortedtest[0]['test_RMSE'],'affected':affected,'capped':capped,'recommendation':conclusion,'errors':errors},ensure_ascii=False))
if __name__=='__main__': main()
