from pathlib import Path
import json,hashlib,datetime,csv,math
from collections import Counter
import numpy as np
import scipy
from scipy.stats import binomtest,permutation_test
REPO=Path('${PROJECT_ROOT}');B=REPO/'05_Experimentos_LLM/P2_COMPLEMENTAR_MUNDI';P=B/'RECONCILIACAO_UNIFICADA/ABERTURA_CONTROLADA_HISTORICA_V1';O=P/'RESULTADOS_AB_HISTORICO';O.mkdir(exist_ok=True);O.chmod(0o700)
def load(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False)+'\n')
checks={}
for name,h in load(P/'MANIFESTO_PACOTE_PROPOSTA.json').items():
 checks['proposal/'+name]=sha(P/name)==h
for name,h in load(P/'MANIFESTO_FONTES_PRE_ABERTURA.json').items():
 checks['source/'+name]=sha(REPO/name)==h
assert all(checks.values()),[k for k,v in checks.items() if not v]
# Approval is for the complementary historical endpoint only.
auth={'authorized':True,'authority':'Henrique Carqueja','recorded_at':datetime.datetime.now().astimezone().isoformat(),'procedure_sha256':sha(P/'PROCEDIMENTO_E_PLANO.md'),'scope':'Read-only mapping/join and statistical consolidation of historical labels; no new candidate evaluations, simulations, campaigns or principal-M1 closure','future_blind_review':'Analyst/context exposed to A/B is no longer eligible as blinded reviewer; independent future reviewer sees only preserved blinded package','access_sequence_note':'First authorized schema inspection of map headers occurred earlier in this turn, before this manifest revalidation. All pre-opening source hashes match; no label was changed. The deviation in verification order is retained here.'};save(O/'AUTORIZACAO_CONCEDIDA_E_ACESSO.json',auth)
newmap=B/'mapa_privado.json';assert sha(newmap)==load(B/'compromisso_mapa.json')['sha256'];m=load(newmap)
n0=REPO/'05_Experimentos_LLM/P2_V3_20261023';nm=load(n0/'MAPA_CANDIDATO_CONDICAO_PAR_P2_V3.json')
commit=load(n0/'COMPROMISSO_MAPA_CANDIDATOS_P2_V3.json');privpath=n0/'evaluator_private/MAPA_PRIVADO_CANDIDATOS_P2_V3.json'
assert sha(privpath)==nm['private_map_sha256'];assert nm['private_map_commitment_verified'] is True
n0m={x['candidate_id']:{'level':'N0','pair':int(x['pair_id'].replace('CF','')),'condition':x['condition']} for x in nm['mapping']}
rows=load(P/'RESULTADOS_PRE_ABERTURA_CEGOS.json');newids={x['blind_id'] for x in rows if x['level']!='N0'};oldids={x['blind_id'] for x in rows if x['level']=='N0'};assert set(m)==newids and set(n0m)==oldids
joined=[];pairs={};groups={}
for r in rows:
 q=(n0m if r['level']=='N0' else m)[r['blind_id']];assert q['level']==r['level'] and q['condition'] in ['A','B']
 z={**r,'pair':q['pair'],'condition':q['condition']};joined.append(z)
 key=(r['level'],q['pair']);pair=pairs.setdefault(key,{});assert q['condition'] not in pair;pair[q['condition']]=z
for (level,p),v in pairs.items():assert set(v)=={'A','B'}
summary=[];pairrows=[];ds={};criteria={};disagreements=[]
for level,n in [('N0',8),('N1',16),('N2',16)]:
 ps=[(p,v) for (l,p),v in pairs.items() if l==level];assert len(ps)==n
 cells=Counter();pubcells=Counter();delta=[]
 for p,v in sorted(ps):
  a=v['A']['M1_historical']=='PASS';b=v['B']['M1_historical']=='PASS';cells[(a,b)]+=1;delta.append(int(b)-int(a))
  ap=v['A']['public_test_interface_indicator']=='PASS';bp=v['B']['public_test_interface_indicator']=='PASS';pubcells[(ap,bp)]+=1
  pairrows.append({'level':level,'pair':p,'A_M1':a,'B_M1':b,'B_minus_A':int(b)-int(a),'A_public_interface':ap,'B_public_interface':bp})
  if a!=b:disagreements.append({'level':level,'pair':p,'A':'PASS' if a else 'FAIL','B':'PASS' if b else 'FAIL'})
 aonly=cells[(True,False)];bonly=cells[(False,True)];disc=aonly+bonly
 nA=cells[(True,True)]+aonly;nB=cells[(True,True)]+bonly
 summary.append({'level':level,'pairs':n,'A_PASS':nA,'A_n':n,'A_rate':nA/n,'B_PASS':nB,'B_n':n,'B_rate':nB/n,'B_minus_A_percentage_points':100*(nB-nA)/n,'both_PASS':cells[(True,True)],'A_only_PASS':aonly,'B_only_PASS':bonly,'both_FAIL':cells[(False,False)],'discordant_pairs':disc,'McNemar_exact_two_sided':float(binomtest(bonly,disc).pvalue) if disc else 1.0,'public_interface_indicator':{'A_PASS':pubcells[(True,True)]+pubcells[(True,False)],'B_PASS':pubcells[(True,True)]+pubcells[(False,True)],'A_only':pubcells[(True,False)],'B_only':pubcells[(False,True)],'p_exploratory':float(binomtest(pubcells[(False,True)],pubcells[(False,True)]+pubcells[(True,False)]).pvalue) if pubcells[(False,True)]+pubcells[(True,False)] else 1.0,'not_formal_M2':True}})
 ds[level]=np.array(delta)
 for cond in ['A','B']:
  rr=[r for r in joined if r['level']==level and r['condition']==cond];counts=Counter()
  for r in rr:
   f=load(REPO/r['source']);counts.update(f.get('semantic_failure_criteria',[]))
  criteria[level+'_'+cond]=dict(counts)
test=permutation_test((ds['N1'],ds['N2']),lambda a,b:np.mean(b)-np.mean(a),permutation_type='independent',n_resamples=99999,random_state=20261128,alternative='two-sided')
interaction={'statistic_B_minus_A_N2_minus_N1':float(test.statistic),'percentage_points':float(test.statistic)*100,'permutation_p_two_sided':float(test.pvalue),'n_resamples':99999,'seed':20261128,'assumption':'Exchangeability of paired B-A differences across levels; exploratory, not guaranteed causal randomization test','scipy':scipy.__version__,'N1_A_to_N2_A_percentage_points':100*(summary[2]['A_rate']-summary[1]['A_rate']),'N1_B_to_N2_B_percentage_points':100*(summary[2]['B_rate']-summary[1]['B_rate'])}
existing=load(n0/'ANALISE_M1_M4_P2_V3/RESULTADOS_M1_M4_P2_V3.json');assert existing['conditions']['A']['M1_semantic_pass']==summary[0]['A_PASS'] and existing['conditions']['B']['M1_semantic_pass']==summary[0]['B_PASS']
# Do not promote the usage-limit event to a mathematical failure.
quota=[r for r in joined if r['level']!='N0' and m[r['blind_id']]['run_id']=='N2-CF09-A'];assert len(quota)==1
incident={'level':quota[0]['level'],'condition':quota[0]['condition'],'pair':quota[0]['pair'],'type':'usage_limit_operational_collection_incident','historical_label_preserved':quota[0]['M1_historical'],'quota_is_not_automatic_mathematical_failure':True,'no_session_repeated':True,'included_in_planned_denominator':True}
result={'scope':'Post-hoc complementary historical evaluator; original and strict protocols preserved','summary':summary,'discordant_pairs':disagreements,'interaction':interaction,'criterion_failures_overlapping_not_causal':criteria,'operational_incident':incident,'N0_frozen_M1_M4':{'conditions':existing['conditions'],'paired_inference':existing['paired_inference']},'N1_N2_formal_M2_M3_M4':'NOT_AVAILABLE','strict_primary':{'FAIL':5,'PENDING':59,'unchanged':True},'map_integrity':{'N1_N2_commitment_verified':True,'N0_original_private_hash_verified':True},'source_checks_count':len(checks),'all_source_checks_match':True,'no_candidate_evaluations_performed':True}
save(O/'RESULTADOS_AB_HISTORICO.json',result);save(O/'JUNCAO_INDIVIDUAL_RESTRITA.json',joined);save(O/'VERIFICACAO_HASHES.json',checks)
for name,data in [('PARES_AB.csv',pairrows),('M1_TAXAS_E_MCNEMAR.csv',[{k:v for k,v in x.items() if k!='public_interface_indicator'} for x in summary]),('PARES_DISCORDANTES.csv',disagreements)]:
 with (O/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
# Ensure primary fichas remain identical after the join.
assert all(sha(B/'pacote_cego'/cid/'ficha.json')==h for cid,h in load(P/'PRESERVACAO_M1_PRINCIPAL.json')['ficha_hashes'].items())
print(json.dumps(result,indent=2,ensure_ascii=False))
