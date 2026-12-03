"""Deferred A/B table: refuses to read mapping before frozen principal M1."""
import sys,json,csv
from pathlib import Path
B=Path(__file__).resolve().parent.parent;sys.path.insert(0,str(B));from campanha import read,sha,verify_map
D=Path(__file__).resolve().parent
freeze=B/'congelamento_m1.json'
if not freeze.exists():raise SystemExit('BLOQUEADO: M1 principal não encerrada; mapa A/B não aberto.')
for cid,h in read(freeze).items():
 if sha(B/'pacote_cego'/cid/'ficha.json')!=h:raise SystemExit('Ficha M1 alterada')
verify_map()
# Only beyond this gate may condition identities be joined.
mapping=read(B/'mapa_privado.json');out=[]
for level in ['N1','N2']:
 for condition in ['A','B']:
  rr=[(cid,row) for cid,row in mapping.items() if row['level']==level and row['condition']==condition]
  old=[read(D/'original_em_N1_N2'/f'{cid}.json')['semantic_pass'] for cid,row in rr]
  new=[read(B/'pacote_cego'/cid/'ficha.json')['M1'] for cid,row in rr]
  out.append({'campaign':level,'condition':condition,'n':len(rr),'original_PASS':old.count('PASS'),'original_FAIL':old.count('FAIL'),'rigorous_PASS':new.count('PASS'),'rigorous_FAIL':new.count('FAIL'),'rigorous_PENDING':new.count('PENDING'),'definitive_disagreements':sum(a!=b for a,b in zip(old,new) if a in ['PASS','FAIL'] and b in ['PASS','FAIL'])})
# N0 aggregate A/B release requires its existing published map schema to be handled separately.
with (D/'TABELA_AB_N1_N2.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print('N1/N2 A/B table released after principal freeze. N0 rigorous post-hoc pending must not be imputed.')
