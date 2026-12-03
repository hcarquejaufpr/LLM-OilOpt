import sys,json,random,secrets,shutil,hashlib
from pathlib import Path
B=Path(__file__).resolve().parent.parent;sys.path.insert(0,str(B));from campanha import read,write,sha
from semantica import render,mask
O=B.parent/'P2_V3_20261023';D=Path(__file__).resolve().parent;target=D/'pacote_cego_N0_rigoroso'
if target.exists():raise SystemExit('Pacote existente; não sobrescrever')
candidates=list(sorted((D/'rigoroso_em_N0_validado').glob('*.json')))
if len(candidates)!=16:raise SystemExit('Esperar conclusão dos 16 casos N0')
random.Random(secrets.randbits(256)).shuffle(candidates);mapping={};ledgers={}
for i,p in enumerate(candidates,1):
 cid=f'R0-{i:03}';old=p.stem;mapping[cid]=old
 ledger=render(O/'PACOTE_CEGO_P2_V3'/old,target/cid);ledgers[cid]=ledger
 shutil.copyfile(O/'shared/problema_p2_public.json',target/cid/'problem.json')
 f=read(p);f['candidate_id']=cid
 # Avoid exposed old candidate IDs in derivative text.
 f=json.loads(mask(json.dumps(f,ensure_ascii=False)))
 write(target/cid/'ficha.json',f)
write(D/'privado/mapa_recego_N0.json',mapping);write(D/'privado/ledger_recego_N0.json',ledgers)
write(D/'COMPROMISSO_RECEGO_N0.json',{'sha256':sha(D/'privado/mapa_recego_N0.json'),'purpose':'Hide old candidate IDs whose condition mapping has already been published'})
print('16 N0 candidates reblinded; no A/B map used.')
