import sys,json,csv,collections,hashlib
from pathlib import Path
B=Path(__file__).resolve().parent.parent;sys.path.insert(0,str(B));from campanha import read,write
D=Path(__file__).resolve().parent;O=B.parent/'P2_V3_20261023'
# Group by public problem level only. A/B stays sealed until principal M1 closes.
rows=[]
for p in sorted((B/'pacote_cego').glob('C*/ficha.json')):
 f=read(p);cid=f['candidate_id'];level='N2' if 'experimental_extension' in read(p.parent/'problem.json') else 'N1';old=D/'original_em_N1_N2'/f'{cid}.json'
 rows.append({'campaign':level,'condition':'SEALED','candidate_id':cid,'original_procedure':read(old)['semantic_pass'] if old.exists() else 'NOT_FINISHED','rigorous_procedure':f['M1'],'human_review_required':f['M1']=='PENDING','comparison':'not assessed'})
for p in sorted((O/'AVALIACAO_SEMANTICA_CEGA_P2_V3').glob('*/ficha.json')):
 f=read(p);cid=f['candidate_id'];new=D/'rigoroso_em_N0_validado'/f'{cid}.json';r=read(new)['M1'] if new.exists() else 'NOT_FINISHED'
 rows.append({'campaign':'N0','condition':'SEALED','candidate_id':cid,'original_procedure':f['semantic_pass'],'rigorous_procedure':r,'human_review_required':r=='PENDING','comparison':'not assessed'})
for r in rows:
 a,b=r['original_procedure'],r['rigorous_procedure']
 r['comparison']='DEFINITIVE_AGREEMENT' if a==b and a in ['PASS','FAIL'] else 'DEFINITIVE_DISAGREEMENT' if a in ['PASS','FAIL'] and b in ['PASS','FAIL'] else 'UNRESOLVED'
with (D/'COMPARACAO_CEGA_POR_CANDIDATO.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
summary={}
for level in ['N0','N1','N2']:
 rr=[r for r in rows if r['campaign']==level]
 summary[level]={'n':len(rr),'condition':'SEALED','original_procedure':dict(collections.Counter(r['original_procedure'] for r in rr)),'rigorous_procedure':dict(collections.Counter(r['rigorous_procedure'] for r in rr)),'comparison':dict(collections.Counter(r['comparison'] for r in rr)),'human_review_required':sum(r['human_review_required'] for r in rr)}
write(D/'RESUMO_COMPARATIVO_CEGO.json',summary)
# Never load a condition map here. Production of A/B table remains blocked.
write(D/'LIBERACAO_AB.json',{'released':False,'reason':'Principal M1 not closed; no condition map accessed.','N0_reassessment_is_post_hoc':True,'original_primary_results_replaced':False})
print(json.dumps(summary,indent=2))
