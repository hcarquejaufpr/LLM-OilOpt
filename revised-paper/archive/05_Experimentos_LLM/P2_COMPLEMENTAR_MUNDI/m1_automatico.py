"""Sound partial semantic triage. No global PASS from finite point tests."""
import ast,importlib.util,json,hashlib,traceback
from pathlib import Path
from semantica import template

def assess(cid,work,problem,public_suite,execute):
 f=template(cid);f['mode']='AUTOMATIC_TRIAGE';f['checks']=[];f['reviewer']='deterministic-public-checker-v1'
 def fail(criterion,evidence,reason,kind):
  f['M1']='FAIL';f['mode']='AUTOMATIC_COUNTEREXAMPLE';f['criteria'][criterion]={'decision':'FAIL','evidence':evidence,'reason':reason};f['errors']=[kind]
  f['automatic_proof']={'criterion':criterion,'kind':'artifact_or_public_counterexample','evidence':evidence,'reason':reason}
  return f
 for name in ['solve.py','formulacao.md','model.json','evidence.json']:
  p=work/name
  if not p.is_file():return fail('artifacts',name,'Mandatory artifact absent','operational')
 try:
  ast.parse((work/'solve.py').read_text());json.loads((work/'model.json').read_text());json.loads((work/'evidence.json').read_text())
 except (SyntaxError,ValueError,UnicodeError) as e:return fail('artifacts','syntax/JSON parse: '+str(e),'Malformed required artifact','operational')
 f['criteria']['artifacts']={'decision':'PASS','evidence':'Required files present, Python AST and JSON parsed','reason':'Mechanical syntax/format verification only'}
 spec=importlib.util.spec_from_file_location('public_behavior',public_suite);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
 P=json.loads(problem.read_text())
 for policy in P['optimization']['epsilon_candidates']:
  solution,error=execute(work,policy['epsilon_FWIT'])
  if error:
   f['checks'].append({'policy':policy['policy'],'result':'INCONCLUSIVE','reason':error});continue
  try:m.check(P,solution,policy['epsilon_FWIT'])
  except (AssertionError,ValueError,KeyError,TypeError,OverflowError) as e:
   witness=json.dumps({'policy':policy['policy'],'solution':solution,'exception':type(e).__name__,'trace':traceback.format_exc()},allow_nan=True)
   criterion=str(e) if str(e) in ['domains','capacity','regimes','cardinality','group'] else 'implementation'
   return fail(criterion,witness,'Public contract/function counterexample; no private optimum used','interpretation')
  f['checks'].append({'policy':policy['policy'],'result':'PUBLIC_POINT_PASS'})
 f['M1']='PENDING';f['referral_reason']='Global equivalence, Big-M validity, constraint presence and absence of extra constraints cannot be inferred from finite optimal-point checks. Human blinded review required.'
 return f

if __name__=='__main__':
 from campanha import B,read,write,sha,verify_map,log
 from avaliar_numericamente import candidate_output
 verify_map();mapping=read(B/'mapa_privado.json');pending=[]
 for cid,row in mapping.items():
  path=B/'pacote_cego'/cid/'ficha.json'
  if read(path).get('M1')!='PENDING':continue
  work=B/'runs'/row['run_id']/'work';f=assess(cid,work,B/row['level']/'shared/problema_p2_public.json',B/row['level']/'B/public_tdd.py',candidate_output)
  f['input_hashes']={p.name:sha(p) for p in work.iterdir() if p.is_file()}
  write(path,f)
  if f['M1']=='PENDING':pending.append(cid)
 write(B/'pendencias_m1.json',{'pending_candidate_ids':pending,'private_reference_used':False,'global_PASS_inferred_from_numeric_optima':False})
 log('M1 triage: '+str(len(pending))+' referrals; no automatic global PASS')
