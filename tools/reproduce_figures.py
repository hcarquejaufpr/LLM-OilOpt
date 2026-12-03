"""Derivação editorial somente: lê resultados congelados, não importa simuladores/solvers."""
from pathlib import Path
from decimal import Decimal, getcontext
import csv, json, hashlib, shutil, platform
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
import numpy as np
from PIL import Image

getcontext().prec = 50
PACKAGE = Path(__file__).resolve().parents[1]
ROOT = PACKAGE / 'revised-paper/archive'
import argparse
_parser=argparse.ArgumentParser(description='Render archived Figures 2/3 and full tables without experiments')
_parser.add_argument('--output-dir',type=Path,required=True)
OUT=_parser.parse_args().output_dir.resolve()
if OUT.is_relative_to(PACKAGE): raise SystemExit('Output must be outside the release tree')
OUT.mkdir(parents=True,exist_ok=True)
SUP = OUT / 'suplementos'
SUP.mkdir(exist_ok=True)
BASE = ROOT / '05_Experimentos_LLM/P2_COMPLEMENTAR_MUNDI'
PLAN = BASE / 'RECONCILIACAO_UNIFICADA/PLANO_FECHAMENTO_ARTIGO'
COMP = PLAN / 'BENCHMARK_UNIFORME_PROPOSTO'
OLD = ROOT / '03_Modelo_Reduzido/P2_ARTIGO_20261022/VALIDACAO_FISICA_POS_OTIMIZACAO_P2_V3_20261025'
REP = ROOT / '07_Artigo_Codex/REPLICACAO_N2_20261130/Replicacao_N2/Avaliacao_N2_Local'
sources = {}
checks = []
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def register(p):
    p = Path(p); sources[str(p.relative_to(ROOT))] = digest(p)
    return p
def rows(p):
    with register(p).open(newline='') as f: return list(csv.DictReader(f))
def js(p): return json.loads(register(p).read_text(), parse_float=Decimal)
def D(x): return Decimal(str(x))
def check(name, test):
    assert test, name
    checks.append(name)
def writecsv(name, records):
    with (SUP/name).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(records[0])); w.writeheader(); w.writerows(records)
def cp(p, name):
    register(p); shutil.copyfile(p, SUP/name)
    check('cópia integral: '+name, digest(p)==digest(SUP/name))

original = rows(OLD/'TABELA_POLITICAS.csv')
extended = rows(BASE/'ANALISES_COMPLEMENTARES_POSTERIORES/VALIDACAO_FISICA_N2.csv')
comparator = rows(COMP/'COMPARACAO_FISICA_N0_N1.csv')
refs = {
 'N0/N1': js(ROOT/'05_Experimentos_LLM/P2_V3_20261023/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json')['policies'],
 'N2': js(BASE/'N2/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json')['policies']}
data = []
for group, raw in [('N0/N1', original), ('N2', extended)]:
    check('cinco políticas únicas '+group, [x['policy'] for x in raw]==['P1','P2','P3','P4','P5'])
    for row in raw:
        pol=row['policy']; ref=refs[group][pol]
        phys=js(OLD/f'execucoes/{pol}/RESULTADO_OPM.json') if group=='N0/N1' else js(BASE/f'validacao_fisica_n2/{pol}.json')['physical']
        a={'formulacao':group,'politica':pol}
        for metric in ['FOPT','FWIT']:
            pred=D(row[metric+('_predicted' if group=='N0/N1' else '_model')])
            sim=D(row[metric+'_OPM'])
            check(f'{group} {pol} {metric}: referência e consolidação', pred==D(ref[metric]))
            check(f'{group} {pol} {metric}: resultado físico e consolidação',sim==D(phys[metric+'_OPM_sm3']))
            a[metric+'_previsto_Sm3']=pred
            a[metric+'_OPM_Sm3']=sim
            a[metric+'_erro_percentual_OPM_menos_previsto']=100*(sim-pred)/pred
        a['vazao_total_solicitada_Sm3_d']=sum(map(D,ref['requested']))
        a['epsilon_FWIT_Sm3']=D(ref['epsilon_FWIT'])
        a['FWIT_OPM_menos_epsilon_Sm3']=a['FWIT_OPM_Sm3']-a['epsilon_FWIT_Sm3']
        a['FWIT_OPM_atende']=a['FWIT_OPM_menos_epsilon_Sm3']<=0
        a['horizonte_dias']=phys['horizon_days']
        a['WBHP_max_bar']=max(D(v['WBHP_max_barsa']) for v in phys['wells'].values())
        check(f'{group} {pol}: horizonte e WBHP', abs(D(a['horizonte_dias'])-3600)<D('0.000001') and a['WBHP_max_bar']<=D('420.001'))
        data.append(a)
writecsv('S1_previsoes_e_simulacoes_completas.csv',data)
gains=[]
for row in comparator:
    p=row['policy']; x=next(x for x in data if x['formulacao']=='N0/N1' and x['politica']==p)
    a={'politica':p, 'Q_solicitada_otimizada_Sm3_d':row['Q_requested_optimized'], 'Q_solicitada_minima_dispersao_Sm3_d':row['Q_requested_comparator']}
    check(p+': igualdade total solicitada até 1e-9',abs(D(row['Q_requested_optimized'])-D(row['Q_requested_comparator']))<D('1e-9'))
    for m in ['FOPT','FWIT']:
        o=D(row[m+'_optimized']); u=D(row[m+'_comparator'])
        check(p+' '+m+': mesma solução original',o==x[m+'_OPM_Sm3'])
        a[m+'_otimizada_Sm3']=o; a[m+'_minima_dispersao_Sm3']=u
        a['delta_'+m+'_percentual']=100*(o-u)/u
    a['epsilon_FWIT_Sm3']=row['epsilon']
    for typ, key in [('otimizada','optimized'),('minima_dispersao','comparator')]:
        a['FWIT_'+typ+'_menos_epsilon_Sm3']=D(row['FWIT_'+key])-D(row['epsilon'])
    gains.append(a)
writecsv('S2_comparacao_minima_dispersao_completa.csv',gains)
baseline_f=D(comparator[-1]['FOPT_comparator']); baseline_w=D(comparator[-1]['FWIT_comparator'])
writecsv('S1_caso_base_nominal.csv',[{'vazao_por_injetor_Sm3_d':'79.5','vazao_total_Sm3_d':'636','FOPT_OPM_Sm3':baseline_f,'FWIT_OPM_Sm3':baseline_w}])

complement=[]
for p in sorted(REP.glob('FISICA_P*/*/RESULTADO_OPM.json')):
    j=js(p); pol=j['policy'][:2]; ref=next(a for a in data if a['formulacao']=='N2' and a['politica']==pol)
    a={'execucao':j['policy'],'politica':pol,'horizonte_dias':j['horizon_days'],'WBHP_max_bar':max(v['WBHP_max_barsa'] for v in j['wells'].values())}
    for m in ['FOPT','FWIT']:
        value=D(j[m+'_OPM_sm3']); r=ref[m+'_OPM_Sm3']; delta=value-r
        a[m+'_OPM_Sm3']=value; a[m+'_referencia_fisica_Sm3']=r
        a['delta_'+m+'_Sm3']=delta; a['delta_'+m+'_absoluto_percentual']=100*abs(delta)/r
    a['epsilon_FWIT_Sm3']=ref['epsilon_FWIT_Sm3']
    a['FWIT_menos_epsilon_Sm3']=a['FWIT_OPM_Sm3']-ref['epsilon_FWIT_Sm3']
    a['FWIT_atende']=a['FWIT_menos_epsilon_Sm3']<=0
    check(j['policy']+': horizonte e WBHP',abs(D(a['horizonte_dias'])-3600)<D('0.000001') and a['WBHP_max_bar']<=D('420.001'))
    complement.append(a)
check('sete execuções complementares',len(complement)==7)
check('P5_REF repete FOPT e FWIT',all(next(a for a in complement if a['execucao']=='P5_REF')['delta_'+m+'_Sm3']==0 for m in ['FOPT','FWIT']))
check('quatro execuções e duas políticas atendem FWIT',sum(a['FWIT_atende'] for a in complement)==4 and len({a['politica'] for a in complement if a['FWIT_atende']})==2)
writecsv('S3_sete_simulacoes_complementares.csv',complement)
for p,n in [(OLD/'TABELA_POLITICAS.csv','original_Tabela5_N0_N1.csv'),(BASE/'ANALISES_COMPLEMENTARES_POSTERIORES/VALIDACAO_FISICA_N2.csv','original_Tabela5_N2.csv'),(COMP/'COMPARACAO_FISICA_N0_N1.csv','original_Tabela6_comparacao.csv'),(COMP/'CONSOLIDACAO_FINAL/TABELA_FISICA_COMPLETA.csv','original_Tabela6_fisica_completa.csv'),(COMP/'CONSOLIDACAO_FINAL/VAZOES_POR_INJETOR.csv','original_Tabela6_vazoes_por_injetor.csv'),(PLAN/'RETORNO_MARGINAL_N0.csv','original_retorno_marginal_N0.csv'),(PLAN/'RETORNO_MARGINAL_N2.csv','original_retorno_marginal_N2.csv')]: cp(p,n)
register(COMP/'DEFINICAO_COMPARADOR.md')
geo=ROOT/'07_Artigo_Codex/REVISAO_DEFICIT_WBHP_20261130'
cert=js(geo/'certificado_geometrico.json')
membership=rows(geo/'geometria_conjunta.csv')
check('dez políticas fora do fecho: classificação documental',len(membership)==10 and all(a['inside_convex_hull']=='False' for a in membership))
cal=[a for a in rows(geo/'dados_poco_cenario.csv') if a['group']=='cal51']
check('51 cenários com oito poços',len(cal)==408 and len({a['case_id'] for a in cal})==51)
check('faixa total calibrada 556–636',min(D(a['Q']) for a in cal)==556 and max(D(a['Q']) for a in cal)==636)
check('certificado de separação q2+q4',D(cert['min_cal_q2_plus_q4'])==89 and all(D(refs[g][p]['requested'][1])+D(refs[g][p]['requested'][3])==69 for g in refs for p in refs[g]))

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.5,'axes.titlesize':8,'axes.labelsize':8,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':6.5,'axes.linewidth':.65,'lines.linewidth':.9,'svg.fonttype':'none','pdf.fonttype':42,'savefig.facecolor':'white'})
BLUE='#0072B2'; ORANGE='#D55E00'
fmt=FuncFormatter(lambda x,pos: f'{x:g}'.replace('.',','))
def clean(ax):
    ax.spines[['top','right']].set_visible(False)
    ax.grid(color='#dddddd',linewidth=.4,zorder=0)
    ax.xaxis.set_major_formatter(fmt); ax.yaxis.set_major_formatter(fmt)
def save(fig, stem):
    for ext in ['svg','pdf','png']: fig.savefig(OUT/f'{stem}.{ext}',dpi=300)
    plt.close(fig)

fig,(ax,bx)=plt.subplots(1,2,figsize=(150/25.4,83/25.4),gridspec_kw={'width_ratios':[1.25,1]})
fig.subplots_adjust(left=.10,right=.985,top=.89,bottom=.31,wspace=.37)
for group,col,marker,size in [('N0/N1',BLUE,'o',5.5),('N2',ORANGE,'D',3.5)]:
    sub=[a for a in data if a['formulacao']==group]
    for typ,ls,face in [('previsto','--','white'),('OPM','-',col)]:
        ax.plot([float(a['FWIT_'+typ+'_Sm3'])/1e6 for a in sub],[float(a['FOPT_'+typ+'_Sm3'])/1e3 for a in sub],color=col,ls=ls,marker=marker,markersize=size,markerfacecolor=face,markeredgewidth=.85,label=f'{group} · '+('previsto' if typ=='previsto' else 'OPM'),zorder=3)
ax.scatter([float(baseline_w)/1e6],[float(baseline_f)/1e3],marker='*',s=52,color='#222222',zorder=5,label='Base nominal · OPM')
for i,a in enumerate([a for a in data if a['formulacao']=='N0/N1']):
    offsets=[(0,7),(-3,7),(-5,-13),(-23,-17),(9,-5)]
    ax.annotate(a['politica'],(float(a['FWIT_OPM_Sm3'])/1e6,float(a['FOPT_OPM_Sm3'])/1e3),xytext=offsets[i],textcoords='offset points',fontsize=6.5,color='#333333',arrowprops={'arrowstyle':'-','lw':.45,'color':'#666666'} if i>=3 else None)
ax.set(title='(a) Produção e injeção acumuladas',xlabel='FWIT (10⁶ Sm³)',ylabel='FOPT (10³ Sm³)',xlim=(1.46,2.36),ylim=(476,514))
ax.set_xticks([1.5,1.75,2,2.25]);clean(ax)
ax.legend(loc='upper left',bbox_to_anchor=(-.12,-.28),ncol=2,columnspacing=.9,handlelength=1.9,frameon=False)
pols=['P1','P2','P3','P4','P5']; xp=np.arange(5)
for group,col,offset in [('N0/N1',BLUE,-.15),('N2',ORANGE,.15)]:
    sub=[a for a in data if a['formulacao']==group]
    for metric,off,hatch in [('FOPT',-.07,''),('FWIT',.07,'///')]:
        bx.bar(xp+offset+off,[float(a[metric+'_erro_percentual_OPM_menos_previsto']) for a in sub],width=.13,color=col,alpha=1 if metric=='FOPT' else .28,hatch=hatch,edgecolor=col,linewidth=.6,label=f'{group} · {metric}',zorder=3)
bx.axhline(0,color='#555555',lw=.7)
bx.set(title='(b) Desvios de previsão',ylabel='100 × (OPM − previsto) / previsto (%)',ylim=(-1.5,2.65),xticks=xp,xticklabels=pols,xlabel='Política')
clean(bx); bx.set_xticks(xp,pols)
bx.legend(loc='upper left',bbox_to_anchor=(-.13,-.28),ncol=2,columnspacing=.8,handlelength=1.2,frameon=False)
save(fig,'fig55_previsoes_e_opm')

fig,ax=plt.subplots(figsize=(150/25.4,47/25.4))
fig.subplots_adjust(left=.10,right=.975,top=.78,bottom=.27)
y=np.arange(5)
oil=[float(a['delta_FOPT_percentual']) for a in gains]
water=[float(a['delta_FWIT_percentual']) for a in gains]
ax.barh(y,water,height=.57,color=BLUE,label='FWIT',zorder=3)
ax.barh(y,oil,height=.57,color=ORANGE,label='FOPT',zorder=3)
for i,(o,w) in enumerate(zip(oil,water)):
    ax.text(o+.075,i,f'+{o:.3f}%'.replace('.',','),va='center',ha='left',fontsize=7)
    ax.text(w-.075,i,('0,000%' if w==0 else f'{w:.3f}%'.replace('.',',')),va='center',ha='right',fontsize=7)
ax.axvline(0,color='#555555',lw=.7)
ax.set(yticks=y,yticklabels=pols,xlim=(-3.75,2.2),ylim=(4.55,-.55),xlabel='Variação em relação à mínima dispersão (%)')
clean(ax);ax.set_yticks(y,pols);ax.grid(axis='y',visible=False)
ax.legend(loc='lower center',bbox_to_anchor=(.5,1.025),ncol=2,frameon=False,fontsize=7.5)
save(fig,'fig55_ganhos_minima_dispersao')

for source,expected in sources.items(): check('SHA-256 fonte preservada: '+source,digest(ROOT/source)==expected)
summary={'fontes_sha256':sources,'verificacoes_aprovadas':checks,'numero_verificacoes':len(checks),'largura_mm':150,'altura_figura1_mm':83,'altura_figura2_mm':47,'dpi_png':300,'erros':'100*(OPM-previsto)/previsto','variacoes':'100*(otimizada-minima_dispersao)/minima_dispersao','precisao_decimal_calculos':50,'arredondamento_previo':False,'python':platform.python_version(),'matplotlib':matplotlib.__version__,'PNG':{},'maximos_complementares':{m:{'absoluto_Sm3':str(max(abs(a['delta_'+m+'_Sm3']) for a in complement)),'percentual':str(max(a['delta_'+m+'_absoluto_percentual'] for a in complement))} for m in ['FOPT','FWIT']}}
for p in OUT.glob('*.png'):
    im=Image.open(p); summary['PNG'][p.name]={'pixels':im.size,'dpi':im.info.get('dpi')}
    assert abs(im.info['dpi'][0]-300)<.01
(OUT/'VERIFICACAO.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False))
print(json.dumps({'verificacoes':len(checks),'fontes':len(sources),'png':summary['PNG'],'maximos':summary['maximos_complementares']},ensure_ascii=False,indent=2))
