"""Evidence locator, not a keyword semantic judge; preserves primary verdicts."""
import ast,json,re,sys
from pathlib import Path
B=Path(__file__).resolve().parent.parent;sys.path.insert(0,str(B));from campanha import read,write
from semantica import CRITERIA
OUT=Path(__file__).resolve().parent/'evidencias_principal'
terms={'architecture':r'requested|realized|FOPT|FWIT','domains':r'bound|domain|79\.5|fixed','capacity':r'636|capacity_requested','normalization':r'600|80|20|normaliz','deficits':r'deficit|layer1','clipping':r'clip|regime|max\(|minimum|maximum','pwl':r'lambda|adjacen|SOS2|pwl|segment','big_m':r'big.?m|deficit_bounds|impli','objective':r'FOPT|maximiz|objective|\.c\b','budget':r'epsilon|FWIT','no_extra_constraints':r'WBHP|deficit_bounds|realized_bounds','no_hardcode':r'P[1-5]|reference|referencia','implementation':r'addConstr|milp|constraint|\.le\(|\.eq\(|\.ge\(','regimes':r'regime|binary|bin.r|90|integrality','cardinality':r'max_high|cardinal|sum.*y|sum.*regime','group':r'group_capacity|300|INJECT[678]'}
for d in sorted((B/'pacote_cego').glob('C*')):
 f=read(d/'ficha.json');e={}
 for key in CRITERIA:
  hits=[]
  pattern=terms.get(key)
  if pattern:
   for name in ['solve.py','formulacao.md','model.json']:
    p=d/name
    if not p.exists():continue
    for n,line in enumerate(p.read_text(errors='replace').splitlines(),1):
     if re.search(pattern,line,re.I):hits.append({'file':name,'line':n,'text':line[:400]})
  e[key]={'primary_decision':f['criteria'][key]['decision'],'evidence_candidates':hits[:60],'interpretation':'Search hits locate material for review; they neither prove completeness nor approve this criterion.'}
 write(OUT/f'{d.name}.json',{'candidate_id':d.name,'M1':f['M1'],'criteria':e,'primary_record_modified':False,'condition_map_used':False})
print('Evidence locators for 64 blinded candidates produced; no primary decision changed.')
