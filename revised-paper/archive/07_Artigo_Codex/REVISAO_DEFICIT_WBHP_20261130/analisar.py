#!/usr/bin/env python3
"""Análise documental: lê somente calibração51 e referências/resultados existentes.
Não importa executores do estudo; não ajusta modelos nem resolve políticas.
linprog é usado exclusivamente para pertinência geométrica ao fecho convexo.
"""
from pathlib import Path
import csv, json, hashlib, sys, os
os.environ.setdefault('MPLCONFIGDIR','/tmp/revisao-deficit-mpl')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
B=ROOT/'03_Modelo_Reduzido/P2_ARTIGO_20261022'
C=ROOT/'05_Experimentos_LLM/P2_COMPLEMENTAR_MUNDI'
FIG=HERE/'figuras'; FIG.mkdir(exist_ok=True)
SOURCES={}
def readjson(p):
    SOURCES[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
    return json.loads(p.read_text())
def readcsv(p):
    SOURCES[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
    with p.open() as f:return list(csv.DictReader(f))
def dumpcsv(name,rows):
    with (HERE/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def table(rows,cols=None):
    cols=cols or list(rows[0]); fmt=lambda v: f'{v:.6f}' if isinstance(v,(float,np.floating)) else str(v)
    return '\n'.join(['|'+'|'.join(cols)+'|','|'+'|'.join(['---']*len(cols))+'|']+['|'+'|'.join(fmt(r[c]) for c in cols)+'|' for r in rows])
W=[f'INJECT{i}' for i in range(1,9)]
models=readjson(B/'P2_CAMADA1_MODELOS.json')['models']
public=readjson(C/'N2/shared/problema_p2_public.json')
cal=readcsv(B/'P2_CAMADA1_DATASET.csv')
assert len(cal)==51 and len({r['case_id'] for r in cal})==51
assert not ({r['case_id'] for r in cal}&({f'C{i:03}' for i in range(37,45)}|{f'P2R{i:02}' for i in range(1,9)}))
for r in cal:
    for k in list(r):
        if k not in ['case_id','source','split']:r[k]=float(r[k])
refs={g:readjson(p)['policies'] for g,p in [('N0/N1',C/'N1/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json'),('N2',C/'N2/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json')]}
ref0=readjson(ROOT/'05_Experimentos_LLM/P2_V3_20261023/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json')['policies']
assert all(np.allclose(ref0[p]['requested'],refs['N0/N1'][p]['requested'],rtol=0,atol=1e-8) for p in ref0)
def pred(q,w,pwl=False):
    return pred_features(sum(q),q[W.index(w)],w,pwl)
def pred_features(total,requested,w,pwl=False):
    Q=(total-600)/20; own=(requested-80)/20
    def square(x,key):
        if not pwl:return x*x
        fn=public['pwl_functions'][key];ns=fn['nodes']
        assert ns[0]-1e-8<=x<=ns[-1]+1e-8,(key,x)
        return float(np.interp(x,ns,fn['values']))
    # Only evaluate squares actually present in this well's model.
    vals={'intercept':1.,'own':own,'Q':Q}
    if 'own2' in models[w]['feature_names']:vals['own2']=square(own,'own2_INJECT3')
    if 'Q2' in models[w]['feature_names']:vals['Q2']=square(Q,'Q2')
    d=sum(b*vals[k] for k,b in zip(models[w]['feature_names'],models[w]['coefficients']))
    clipped=float(np.clip(d,0,requested))
    return d,clipped,requested-clipped
# Load ONLY rows belonging to the 51 cases. Other rows are not analyzed.
physical={}
for source,p in [('stage2',ROOT/'03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/REQUESTED_VS_REALIZED.csv'),('p2_e1',B/'P2_E1_REQUESTED_VS_REALIZED.csv'),('p2_e3',B/'P2_E3_REQUESTED_VS_REALIZED.csv')]:
    ids={r['case_id'] for r in cal if r['source']==source}
    for r in readcsv(p):
        if r['case_id'] not in ids:continue
        physical[(r['case_id'],r['well'])]={'WBHP':float(r['WBHP_max_bar' if source=='stage2' else 'WBHP_max']), 'near_days':float(r['time_ge419_9_days_approx' if source=='stage2' else 'time_ge419_9_days'])}
rows=[]
def add(group,cid,q,opm,ph):
    for i,w in enumerate(W):
        d,c,r=pred(q,w);dp,cp,rp=pred(q,w,True)
        row=dict(group=group,case_id=cid,well=w,q=q[i],Q=sum(q),d_raw=d,d_clip=c,r_cont=r,d_pwl=dp,d_clip_pwl=cp,r_pwl=rp,r_OPM=opm[i],d_observed=q[i]-opm[i],WBHP=ph[w]['WBHP'],near_days=ph[w]['near_days'])
        for suffix,value in [('',d),('_pwl',dp)]:
            row['regime'+suffix]='low' if value<=0 else ('high' if value>=q[i] else 'mid')
        rows.append(row)
for r in cal:
    add('cal51',r['case_id'],[r[w+'_req'] for w in W],[r[w+'_real'] for w in W],{w:physical[(r['case_id'],w)] for w in W})
for group,pols in refs.items():
    for p,ref in pols.items():
        if group=='N0/N1':raw=readjson(B/f'VALIDACAO_FISICA_POS_OTIMIZACAO_P2_V3_20261025/execucoes/{p}/RESULTADO_OPM.json')
        else:raw=readjson(C/f'validacao_fisica_n2/{p}.json')['physical']
        wells=raw['wells'];opm=[wells[w]['WWIR_time_weighted_mean_sm3_day'] for w in W]
        # Preserve only directly tabulated days: no conversion from sample counts.
        ph={w:{'WBHP':wells[w]['WBHP_max_barsa'],'near_days':None} for w in W}
        add(group,p,ref['requested'],opm,ph)
        assert np.allclose([x['r_pwl'] for x in rows[-8:]],ref['realized'],rtol=0,atol=2e-7)
dumpcsv('dados_poco_cenario.csv',rows)
# Count regimes; zero belongs to low, boundaries thus not double counted.
counts=[]
for g in ['cal51','N0/N1','N2']:
    for w in W+['TODOS']:
        rr=[r for r in rows if r['group']==g and (r['well']==w or w=='TODOS')]
        for tag,key in [('continuo','d_raw'),('PWL','d_pwl')]:
            ds=[r[key] for r in rr]
            counts.append(dict(group=g,well=w,modelo=tag,n=len(rr),negativos=sum(d<0 for d in ds),zeros=sum(d==0 for d in ds),low=sum(d<=0 for d in ds),mid=sum(0<r[key]<r['q'] for r in rr),high=sum(r[key]>=r['q'] for r in rr),min=min(ds),max=max(ds)))
dumpcsv('regimes_clipping.csv',counts)
precision=[]
for g in ['cal51','N0/N1','N2']:
    rr=[r for r in rows if r['group']==g]
    precision.append(dict(group=g,tolerancia=1e-10,negativos=sum(r['d_raw'] < -1e-10 for r in rr),zeros_numericos=sum(abs(r['d_raw'])<=1e-10 for r in rr),positivos=sum(r['d_raw']>1e-10 for r in rr)))
dumpcsv('precisao_deficit.csv',precision)
# Ranges and extrapolation: q compared to q, realized compared to realized.
ranges=[]
for w in W+['TOTAL']:
    cs=[r for r in rows if r['group']=='cal51' and r['well']==w]
    if w=='TOTAL':q=[r['Qtotal_req'] for r in cal];real=[r['Qtotal_real'] for r in cal]
    else:q=[r['q'] for r in cs];real=[r['r_OPM'] for r in cs]
    ranges.append(dict(well=w,q_min=min(q),q_max=max(q),r_OPM_min=min(real),r_OPM_max=max(real)))
dumpcsv('dominio_calibracao.csv',ranges)
rangeby={r['well']:r for r in ranges}
totals=[];extrap=[]
# Geometry on 7 varying q's; no benchmark model is solved.
points=np.array([[r[w+'_req'] for w in W[1:]] for r in cal]); geom=[]
for g,pols in refs.items():
    for p,ref in pols.items():
        rr=[r for r in rows if r['group']==g and r['case_id']==p]
        totals.append(dict(group=g,policy=p,Q=sum(r['q'] for r in rr),R_model=sum(r['r_pwl'] for r in rr),R_OPM=sum(r['r_OPM'] for r in rr),d_model=sum(r['d_clip_pwl'] for r in rr),d_OPM=sum(r['d_observed'] for r in rr),WBHP_max=max(r['WBHP'] for r in rr)))
        for w in W+['TOTAL']:
            rrw=rr if w=='TOTAL' else [r for r in rr if r['well']==w]
            bounds=rangeby[w]
            for var,key,prefix in [('q','q','q'),('r_model','r_pwl','r_OPM'),('r_OPM','r_OPM','r_OPM')]:
                val=sum(r[key] for r in rrw);lo,hi=bounds[prefix+'_min'],bounds[prefix+'_max']
                extrap.append(dict(group=g,policy=p,well=w,variable=var,value=val,cal_min=lo,cal_max=hi,outside=val<lo-1e-6 or val>hi+1e-6,below=max(lo-val,0),above=max(val-hi,0)))
        target=np.array(ref['requested'][1:]); res=linprog(np.zeros(51),A_eq=np.vstack([np.ones(51),(points/20).T]),b_eq=np.r_[1,target/20],bounds=(0,None),method='highs')
        assert res.status in [0,2],res.message
        geom.append(dict(group=g,policy=p,inside_convex_hull=res.success,status=res.status))
assert min(r['INJECT2_req']+r['INJECT4_req'] for r in cal)==89.
assert all(abs(ref['requested'][1]+ref['requested'][3]-69)<1e-8 for pols in refs.values() for ref in pols.values())
(HERE/'certificado_geometrico.json').write_text(json.dumps({'min_cal_q2_plus_q4':89.,'all_policies_q2_plus_q4':69.,'separation_sm3_day':20.,'affine_rank_q2_to_q8':int(np.linalg.matrix_rank(points-points[0]))},indent=2)+'\n')
dumpcsv('politicas_totais.csv',totals);dumpcsv('extrapolacao.csv',extrap);dumpcsv('geometria_conjunta.csv',geom)
assoc=[]
for g in ['cal51','N0/N1','N2']:
    rr=[r for r in rows if r['group']==g]
    for tol in [1e-6,1e-4]:
        for near in [False,True]:
            ss=[r for r in rr if (r['WBHP']>=419.9)==near]
            assoc.append(dict(group=g,tol_deficit=tol,WBHP_ge419_9=near,n=len(ss),deficit_positive=sum(r['d_observed']>tol for r in ss),deficit_zero_or_tiny=sum(abs(r['d_observed'])<=tol for r in ss),deficit_negative=sum(r['d_observed'] < -tol for r in ss),mean_deficit=float(np.mean([r['d_observed'] for r in ss])) if ss else 0))
dumpcsv('associacao_WBHP.csv',assoc)
# scientific figures, vector SVG + 300 dpi PNG; do not fabricate measurements.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.titlesize':9,'axes.labelsize':8,'legend.fontsize':7,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','savefig.dpi':300})
colors={'cal51':'#666666','N0/N1':'#0072B2','N2':'#D55E00'};markers={'cal51':'o','N0/N1':'^','N2':'s'}
def save(fig,name):
    for ext in ['svg','png']:fig.savefig(FIG/f'{name}.{ext}',dpi=300)
    plt.close(fig)
def style(ax):ax.grid(alpha=.15);ax.set_axisbelow(True)
fig,axs=plt.subplots(1,2,figsize=(7.1,2.8),layout='constrained')
for ax,w,xs in [(axs[0],'INJECT1',np.linspace(421,636,400)),(axs[1],'INJECT3',np.linspace(59.5,140.25,400))]:
    ds=[];cs=[];ps=[]
    for x in xs:
        # Analytical slices in sufficient predictors, no artificial well allocation.
        total,requested=(x,79.5) if w=='INJECT1' else (600.,x)
        d,c,_=pred_features(total,requested,w);dp,_,_=pred_features(total,requested,w,True);ds.append(d);cs.append(c);ps.append(dp)
    ax.plot(xs,ds,'--',color='#777777',label='Déficit bruto contínuo');ax.plot(xs,cs,color='#0072B2',label='Após clipping');ax.plot(xs,ps,':',color='#D55E00',label='Déficit bruto PWL')
    ax.axhline(0,color='k',lw=.5);style(ax)
axs[0].axvspan(421,556,color='#dddddd',alpha=.5);axs[0].set(xlabel='Vazão total solicitada (Sm³/d)',ylabel='Déficit (Sm³/d)',title='(a) INJECT1: q₁ = 79,5 Sm³/d')
axs[1].set(xlabel='Vazão solicitada q₃ (Sm³/d)',ylabel='Déficit (Sm³/d)',title='(b) INJECT3: total = 600 Sm³/d');axs[0].legend(loc='lower right');save(fig,'fig01_clipping')
fig,axs=plt.subplots(1,2,figsize=(7.1,3.0),layout='constrained')
for g in colors:
    rr=[r for r in rows if r['group']==g];a=axs[0]
    a.scatter([r['q'] for r in rr],[r['r_OPM'] for r in rr],s=10 if g=='cal51' else 24,marker=markers[g],facecolors='none',edgecolors=colors[g],alpha=.65,label=g+' OPM')
    if g!='cal51':a.scatter([r['q'] for r in rr],[r['r_pwl'] for r in rr],s=12,marker='+',color=colors[g],label=g+' PWL')
    axs[1].scatter([r['d_observed'] for r in rr],[r['d_clip'] if g=='cal51' else r['d_clip_pwl'] for r in rr],s=12 if g=='cal51' else 26,marker=markers[g],color=colors[g],alpha=.6,label=g)
axs[0].plot([30,150],[30,150],'k--',lw=.6);axs[1].plot([0,12],[0,12],'k--',lw=.6)
axs[0].set(xlabel='Vazão solicitada (Sm³/d)',ylabel='Vazão realizada (Sm³/d)',title='(a) Solicitação e entrega');axs[1].set(xlabel='Déficit observado OPM (Sm³/d)',ylabel='Déficit estimado após clipping (Sm³/d)',title='(b) Déficits: modelo × OPM')
for ax in axs:style(ax);ax.legend()
save(fig,'fig02_solicitada_realizada')
fig,axs=plt.subplots(1,2,figsize=(7.1,2.9),layout='constrained')
for g in colors:
    rr=[r for r in rows if r['group']==g]
    axs[0].scatter([r['WBHP'] for r in rr],[r['d_observed'] for r in rr],s=14 if g=='cal51' else 27,marker=markers[g],color=colors[g],alpha=.6,label=g)
    # Exposure panel only uses directly tabulated days for calibration, no count-to-day assumption for policies.
    if g=='cal51':axs[1].scatter([r['near_days'] for r in rr],[r['d_observed'] for r in rr],s=14,color=colors[g],alpha=.6)
axs[0].axvline(420,color='#CC3311',lw=.8,label='Limite: 420 bar');axs[0].axvline(419.9,color='#999999',ls=':',lw=.6)
axs[0].set(xlabel='WBHP máximo no horizonte (bar absoluto)',ylabel='Déficit médio observado (Sm³/d)',title='(a) Máximo por poço e cenário');axs[1].set(xlabel='Tempo reportado com WBHP ≥ 419,9 bar (dias)',ylabel='Déficit médio observado (Sm³/d)',title='(b) 51 cenários: exposição ao limite')
for ax in axs:style(ax)
axs[0].legend();save(fig,'fig03_deficit_WBHP')
fig,axs=plt.subplots(1,2,figsize=(7.1,3.0),layout='constrained')
axs[0].scatter([r['Qtotal_req'] for r in cal],[r['Qtotal_real'] for r in cal],s=15,color=colors['cal51'],alpha=.6,label='51 cenários')
for g in ['N0/N1','N2']:
    rr=[r for r in totals if r['group']==g]
    axs[0].plot([r['Q'] for r in rr],[r['R_model'] for r in rr],color=colors[g],marker=markers[g],ms=4,lw=.7,label=g+' PWL')
    axs[0].scatter([r['Q'] for r in rr],[r['R_OPM'] for r in rr],color=colors[g],marker='x',s=24,label=g+' OPM')
    for r in rr:axs[0].annotate(r['policy'],(r['Q'],r['R_model']),xytext=(3,-9 if g=='N2' else 5),textcoords='offset points',fontsize=6,color=colors[g])
axs[0].axvspan(556,636,color='#dddddd',alpha=.2);axs[0].axhspan(min(r['Qtotal_real'] for r in cal),max(r['Qtotal_real'] for r in cal),color='#dddddd',alpha=.2)
for i,w in enumerate(W):
    b=rangeby[w];axs[1].plot([b['q_min'],b['q_max']],[i,i],color='#999999',lw=5,solid_capstyle='butt')
    for g,off in [('N0/N1',-.12),('N2',.12)]:
        for j,p in enumerate(['P1','P2','P3','P4','P5']):
            val=refs[g][p]['requested'][i];axs[1].scatter(val,i+off,s=17,marker=markers[g],color=plt.cm.viridis(j/4),edgecolor='k',linewidth=.2)
axs[1].set_yticks(range(8),[str(i) for i in range(1,9)]);axs[1].invert_yaxis()
axs[0].set(xlabel='Vazão total solicitada (Sm³/d)',ylabel='Vazão total realizada (Sm³/d)',title='(a) Totais e domínio marginal');axs[1].set(xlabel='Vazão solicitada individual (Sm³/d)',ylabel='Injetor',title='(b) Faixa dos 51 e políticas')
# Compact legend for policy colors and formulation markers.
from matplotlib.lines import Line2D
handles=[Line2D([],[],marker='o',ls='',color=plt.cm.viridis(j/4),label=p,ms=4) for j,p in enumerate(['P1','P2','P3','P4','P5'])]
axs[1].legend(handles=handles,ncol=3,loc='upper right',fontsize=6);axs[0].legend(fontsize=6)
for ax in axs:style(ax)
save(fig,'fig04_dominio')
# Tables-only technical results, prose interpretation lives in RELATORIO_TECNICO.md.
sections=['# Resultados calculados — somente artefatos existentes','Unidades: Sm³/d e bar absoluto. Tol. extrapolação: 10⁻⁶ Sm³/d; d=0 pertence ao regime baixo. Cada linha é um par cenário–poço, não observação independente.', '## Intervalos dos 51 cenários',table(ranges),'## Totais das políticas',table(totals),'## Clipping agregado',table([r for r in counts if r['well']=='TODOS']),'## Clipping por poço nos 51',table([r for r in counts if r['group']=='cal51']),'## Clipping por poço nas políticas (PWL)',table([r for r in counts if r['group']!='cal51' and r['modelo']=='PWL' and r['well']!='TODOS']),'## Extrapolações marginais detectadas',table([r for r in extrap if r['outside']]),'## Fecho convexo em q₂…q₈',table(geom),'Pertinência geométrica via pesos não negativos somando um, igualdade das sete vazões com escala /20. Não é validação física nem otimização de política.','## Associação WBHP–déficit',table(assoc)]
for g in colors:
    rr=[r for r in rows if r['group']==g];mae=np.mean([abs(r['r_cont' if g=='cal51' else 'r_pwl']-r['r_OPM']) for r in rr]);rmse=np.sqrt(np.mean([(r['r_cont' if g=='cal51' else 'r_pwl']-r['r_OPM'])**2 for r in rr]));mx=max(abs(r['r_cont' if g=='cal51' else 'r_pwl']-r['r_OPM']) for r in rr)
    sections.append(f'{g}: erro de vazão realizada por par cenário–poço: MAE={mae:.6f}, RMSE={rmse:.6f}, máximo absoluto={mx:.6f} Sm³/d. Cal51 é ajuste, não teste independente.')
sections+=['## Precisão da classificação de sinal',table(precision),'A contagem literal de N0/N1 inclui P5/INJECT6 com d≈−1,22×10⁻¹⁵ Sm³/d. Numericamente esse valor é zero; o regime baixo total permanece25.','## Diferença determinística PWL–contínuo (camada 1)']
for g in colors:
    rr=[r for r in rows if r['group']==g];sections.append(f"{g}: máximo |d_PWL−d_cont|={max(abs(r['d_pwl']-r['d_raw']) for r in rr):.9f}; máximo |r_PWL−r_cont|={max(abs(r['r_pwl']-r['r_cont']) for r in rr):.9f} Sm³/d.")
(HERE/'RESULTADOS_CALCULADOS.md').write_text('\n\n'.join(sections)+'\n')
versions={'python':sys.version,'numpy':np.__version__,'matplotlib':matplotlib.__version__}
import scipy
versions['scipy']=scipy.__version__
(HERE/'MANIFESTO_FONTES.json').write_text(json.dumps({'fontes_sha256':SOURCES,'ambiente':versions},indent=2)+'\n')
assert all(hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h for p,h in SOURCES.items())
print('Concluído: 51 cenários, 10 políticas, 488 linhas; fontes preservadas; 4 figuras SVG/PNG.')
