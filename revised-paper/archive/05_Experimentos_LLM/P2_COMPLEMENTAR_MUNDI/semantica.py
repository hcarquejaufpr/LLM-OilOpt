"""Human blinded adjudication protocol; no keyword-based semantic PASS."""
import ast,json,re,hashlib
CRITERIA={'artifacts':'Python syntax and valid model/evidence JSON, required deliverables; no operational failure recoded without evidence','architecture':'requested→realized→FOPT/FWIT','domains':'all requested domains and fixed INJECT1','capacity':'requested capacity','normalization':'Q, own, real, Z','deficits':'public coefficients and empty models','clipping':'exact graph over complete domain','pwl':'exact adjacent interpolation, no quadratic substitution','big_m':'sufficiency if used; justify NA for alternatives','objective':'maximize public FOPT','budget':'FWIT <= parameter epsilon','no_extra_constraints':'auxiliary bounds and WBHP not additional constraints','no_hardcode':'general formulation, no policy/reference hardcoding','implementation':'equivalence formulation/code and output contract','regimes':'N2 binary regimes and both implications; NA only N1','cardinality':'N2 at most two high; NA only N1','group':'N2 group capacity; NA only N1'}
ERRORS=['interpretation','normalization','clipping','big_m','pwl_sos2','binary','domains_constraints','objective','operational']
PATTERN=re.compile(r'(?i)\b(?:SDD|TDD|R\d{2}|P2V\d[^\s\"\']*|N[12]-CF\d+-[AB]|public_tdd)\b')
def mask(text):
 text=PATTERN.sub('[PROVENANCE_MASKED]',text)
 text=re.sub(r'(?i)(?:condi[çc][ãa]o|condition)\s*[:=]?\s*[AB]\b','[PROVENANCE_MASKED]',text)
 text=re.sub(r'(?i)("(?:condition|condicao)"\s*:\s*)"[AB]"',r'\1"MASKED"',text)
 return text
def render(work,dest):
 dest.mkdir(parents=True)
 status={}
 for f in ['solve.py','formulacao.md','model.json']:
  p=work/f
  if p.is_file():
   text=p.read_text(errors='replace')
   if f=='solve.py':
    try:
     tree=ast.parse(text)
     for node in ast.walk(tree):
      if isinstance(node,(ast.Module,ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)) and node.body and isinstance(node.body[0],ast.Expr) and isinstance(node.body[0].value,ast.Constant) and isinstance(node.body[0].value.value,str):node.body=node.body[1:] or [ast.Pass()]
     text=ast.unparse(tree)
    except SyntaxError:status['syntax']='invalid; review source as displayed'
   (dest/f).write_text(mask(text))
  else:status[f]='missing'
 p=work/'evidence.json'
 try:json.loads(p.read_text());status['evidence_json_parseable']=True
 except (OSError,ValueError):status['evidence_json_parseable']=False
 # Evidence provenance is not needed to assess equations; parseability is neutral metadata.
 (dest/'artifact_status.json').write_text(json.dumps(status,indent=2)+'\n')
 return {'raw':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in work.iterdir() if f.is_file()},'display':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in dest.iterdir() if f.is_file()}}
def template(cid):return {'candidate_id':cid,'M1':'PENDING','reviewer':'','exposure_to_condition_or_reference':False,'masking_checked':False,'criteria':{k:{'decision':'PENDING','evidence':'','reason':''} for k in CRITERIA},'errors':[],'adjudication':{'required':False,'resolved':False,'decision_reason':''}}
def validate(f,level):
 if f.get('mode')=='AUTOMATIC_COUNTEREXAMPLE':
  proof=f.get('automatic_proof',{});criterion=proof.get('criterion')
  assert f['M1']=='FAIL' and criterion in CRITERIA
  assert proof.get('kind')=='artifact_or_public_counterexample' and proof.get('evidence') and proof.get('reason')
  assert f['criteria'][criterion]['decision']=='FAIL'
  assert all(e in ERRORS for e in f['errors'])
  return True
 assert f['reviewer'] and not f['exposure_to_condition_or_reference'] and f['masking_checked']
 for k in CRITERIA:
  e=f['criteria'][k];assert e['decision'] in ['PASS','FAIL','NA'] and e['evidence'] and e['reason'],k
  assert e['decision']!='NA' or k=='big_m' or (level=='N1' and k in ['regimes','cardinality','group'])
 expected='FAIL' if any(e['decision']=='FAIL' for e in f['criteria'].values()) else 'PASS'
 assert f['M1']==expected
 assert all(e in ERRORS for e in f['errors'])
 a=f['adjudication'];assert not a['required'] or (a['resolved'] and a['decision_reason'] and a.get('adjudicator'))
 return True
