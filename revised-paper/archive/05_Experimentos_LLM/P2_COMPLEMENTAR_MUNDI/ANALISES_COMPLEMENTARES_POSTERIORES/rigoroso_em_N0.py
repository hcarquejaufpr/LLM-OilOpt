import sys,json,tempfile,shutil,os
from pathlib import Path
B=Path(__file__).resolve().parent.parent;sys.path.insert(0,str(B))
from campanha import read,write
from m1_automatico import assess
from avaliar_numericamente import candidate_output
O=B.parent/'P2_V3_20261023';OUT=Path(__file__).resolve().parent/'rigoroso_em_N0_validado'
for d in sorted((O/'PACOTE_CEGO_P2_V3').glob('P2V3-C*')):
 if os.environ.get('P2_CANDIDATE') and d.name!=os.environ['P2_CANDIDATE']:continue
 target=OUT/f'{d.name}.json'
 if target.exists():continue
 with tempfile.TemporaryDirectory() as t:
  work=Path(t)
  for name in ['solve.py','formulacao.md','model.json','evidence.json']:
   if (d/name).is_file():shutil.copyfile(d/name,work/name)
  (work/'shared').mkdir();shutil.copyfile(O/'shared/problema_p2_public.json',work/'shared/problema_p2_public.json')
  f=assess(d.name,work,O/'shared/problema_p2_public.json',B/'N1/B/public_tdd.py',candidate_output)
 f['post_hoc']=True;f['original_primary_replaced']=False;write(target,f);print(d.name,f['M1'],flush=True)
