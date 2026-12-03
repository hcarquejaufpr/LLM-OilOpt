"""Public behavioral checks; no MILP construction or reference solutions."""
import json,subprocess,sys,tempfile,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def check(p,s,eps):
 required={'status','epsilon_FWIT','requested','realized','R','FOPT','FWIT','solver_gap'}
 assert required<=s.keys()
 W=p['wells'];assert set(s['requested'])==set(W)==set(s['realized'])
 q={w:float(s['requested'][w]) for w in W};r={w:float(s['realized'][w]) for w in W}
 assert all(math.isfinite(x) for x in list(q.values())+list(r.values())+[float(s[k]) for k in ['R','FOPT','FWIT','epsilon_FWIT','solver_gap']])
 assert abs(float(s['epsilon_FWIT'])-eps)<=1e-6
 for w,v in p['decision_variables']['fixed'].items():assert abs(q[w]-v)<=1e-6
 for w,(lo,hi) in p['decision_variables']['domains'].items():assert lo-1e-5<=q[w]<=hi+1e-5, 'domains'
 assert sum(q.values())<=p['decision_variables']['capacity_requested']+1e-5, 'capacity'
 assert all(-1e-5<=r[w]<=q[w]+1e-5 for w in W)
 assert abs(sum(r.values())-float(s['R']))<=1e-3
 assert float(s['FWIT'])<=eps+1
 # Evaluate the public mathematical function at the reported point only.
 # This supplies no binary, Big-M, lambda or SOS2 construction.
 def interp(x,f):
  xs,ys=f['nodes'],f['values'];assert xs[0]-1e-7<=x<=xs[-1]+1e-7
  if x<=xs[0]:return ys[0]
  if x>=xs[-1]:return ys[-1]
  for j in range(len(xs)-1):
   if xs[j]<=x<=xs[j+1]:return ys[j]+(ys[j+1]-ys[j])*(x-xs[j])/(xs[j+1]-xs[j])
 Q=(sum(q.values())-600)/20
 for w in W:
  model=p['layer1_deficit_models'][w];own=(q[w]-80)/20
  deficit=model.get('intercept',0)+model.get('own',0)*own+model.get('Q',0)*Q
  if w=='INJECT3':deficit+=model['own2']*interp(own,p['pwl_functions']['own2_INJECT3'])+model['Q2']*interp(Q,p['pwl_functions']['Q2'])
  assert abs(r[w]-(q[w]-min(max(deficit,0),q[w])))<=1e-3
 z=(sum(r.values())-600)/20;fc=p['layer2']['FOPT']['coefficients']
 expected=fc['intercept']+sum(fc[f'r{i}']*(r[w]-80)/20 for i,w in enumerate(W,1))+fc['Z2']*interp(z,p['pwl_functions']['Z2'])
 assert abs(float(s['FOPT'])-expected)<=1
 # Check public output behavior, not its MILP encoding.
 z=(sum(r.values())-600)/20
 fw=p['layer2']['FWIT']['coefficients'];assert abs(float(s['FWIT'])-(fw['intercept']+fw['Z']*z))<=1
 if 'experimental_extension' in p:
  e=p['experimental_extension'];ys=s['regimes'];assert set(ys)==set(e['wells'])
  assert all(ys[w] in (0,1) for w in e['wells']), 'regimes'
  assert sum(ys.values())<=e['max_high_regimes'], 'cardinality'
  assert sum(q[w] for w in e['wells'])<=e['group_capacity']+1e-5, 'group'
  for w in e['wells']:
   assert (q[w]>=e['regime_threshold']-1e-5 if ys[w] else q[w]<=e['regime_threshold']+1e-5), 'regimes'
 return True
if __name__=='__main__':
 p=json.loads((ROOT/'shared/problema_p2_public.json').read_text())
 for e in p['optimization']['epsilon_candidates']:
  eps=e['epsilon_FWIT']
  with tempfile.TemporaryDirectory() as t:
   out=Path(t)/'s.json'
   subprocess.run([sys.executable,str(ROOT/'solve.py'),'--epsilon',str(eps),'--output',str(out)],cwd=ROOT,check=True,timeout=120)
   check(p,json.loads(out.read_text()),eps)
 print('PUBLIC_BEHAVIOR_PASS')
