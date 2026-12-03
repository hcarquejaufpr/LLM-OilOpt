#!/usr/bin/env python3
"""Post hoc MILP feasible-set audit. Never assigns global PASS."""
import argparse, contextlib, copy, hashlib, importlib.util, itertools, json, os
import subprocess, sys, tempfile, time, warnings, signal, zipfile
from pathlib import Path
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import csr_matrix, block_diag, vstack
from extract import capture

D=Path(__file__).resolve().parent; B=D.parent; ROOT=B.parent/'P2_V3_20261023'
IMAGE='sha256:64905896cff906a60962623f76421519fbbffcfc75f940558170a5765f3a7837'
REF=ROOT/'evaluator_private/RESOLVER_REFERENCIA_V3.py'
CRITERIA=['domains','capacity','clipping','big_m','pwl_sos2','objective','fwit','n2_regimes','n2_cardinality','n2_group']
W=['INJECT'+str(i) for i in range(1,9)]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,x):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def load(p):return json.loads(Path(p).read_text())
def oracle_module():
    s=importlib.util.spec_from_file_location('canonical_reference',REF);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def canonical(P,epsilon=1e12):
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)/'matrix.npz'
        def call():
            m=oracle_module()
            # capture replaces the alias imported before patching as well.
            import scipy.optimize
            m.milp=scipy.optimize.milp
            m.build_and_solve(P,epsilon,'loose_bigM')
        capture(call,p)
        return Matrix(p)

class Matrix:
    def __init__(self,p):
        with zipfile.ZipFile(p) as archive:
            if sum(i.file_size for i in archive.infolist())>64*1024*1024:raise ValueError('matrix decompressed size exceeds budget')
        z=np.load(p,allow_pickle=False);self.c=z['c'];self.ig=z['integrality'];self.lb=z['lb'];self.ub=z['ub']
        self.A=csr_matrix(z['A']);self.lo=z['lo'];self.hi=z['hi'];self.meta=load(str(p)+'.json');self.obs=self.meta['observables'];self.n=len(self.c)
        if not 0<self.n<=4096 or self.A.shape!=(len(self.lo),self.n) or len(self.lo)>20000:raise ValueError('unsupported matrix dimensions')
        if len(self.hi)!=len(self.lo) or any(len(x)!=self.n for x in [self.ig,self.lb,self.ub]):raise ValueError('inconsistent arrays')
        if not np.all(np.isfinite(self.c)) or not np.all(np.isfinite(self.A.data)):raise ValueError('non-finite matrix coefficients')
        if any(np.any(np.isnan(x)) for x in [self.lb,self.ub,self.lo,self.hi]):raise ValueError('NaN bounds')
        if not np.all(np.isin(self.ig,[0,1,2,3])):raise ValueError('unsupported integrality')
    def vec(self,e):
        a=np.zeros(self.n);b=0.
        for k,v in e.items():
            if int(k)==-1:b+=v
            else:a[int(k)]+=v
        return a,b
    def group(self,key):return [self.vec(self.obs[key][w]) for w in W]
    def solve(self,c=None,rows=(),limit=0.5):
        A=self.A;lo=self.lo;hi=self.hi
        if rows:
            A=vstack([A,csr_matrix(np.array([a for a,l,u in rows]))],format='csr')
            lo=np.r_[lo,[l for a,l,u in rows]];hi=np.r_[hi,[u for a,l,u in rows]]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            return milp(np.zeros(self.n) if c is None else c,integrality=self.ig,bounds=Bounds(self.lb,self.ub),constraints=LinearConstraint(A,lo,hi),options={'time_limit':limit,'mip_rel_gap':1e-9,'threads':1})
    def values(self,key,x):return [float(a@x+b) for a,b in self.group(key)]
    def certificate(self,x):
        ax=np.asarray(self.A@x);integer=np.isin(self.ig,[1,3])
        return {'x':np.asarray(x).tolist(),'bounds_max_residual':float(max(0,np.max(self.lb-x),np.max(x-self.ub))),
                'rows_max_residual':float(max(0,np.max(self.lo-ax,initial=0),np.max(ax-self.hi,initial=0))),
                'integrality_max_residual':float(np.max(np.abs(x[integer]-np.round(x[integer])),initial=0)),
                'mapping_independently_verified':self.meta.get('mapping_independently_verified',False)}
    def certified_primal(self,x):
        if x is None or not np.all(np.isfinite(x)):return False
        c=self.certificate(x)
        return max(c['bounds_max_residual'],c['rows_max_residual'],c['integrality_max_residual'])<=1e-6

def extract_candidate(source,problem,epsilon,out):
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as td:
        t=Path(td);(t/'shared').mkdir();(t/'solve.py').write_bytes(source.read_bytes());(t/'shared/problema_p2_public.json').write_bytes(problem.read_bytes())
        for artifact in ('model.json','formulacao.md','evidence.json'):
            p=source.parent/artifact
            if p.is_file():(t/artifact).write_bytes(p.read_bytes())
        export=t/'export';export.mkdir()
        name='p2extract-'+os.urandom(6).hex()
        cmd=['docker','run','--rm','--name',name,'--network','none','--read-only','--user',f'{os.getuid()}:{os.getgid()}','--cpus','1','--memory','2g','--pids-limit','128','--cap-drop','ALL','--security-opt','no-new-privileges','--tmpfs','/tmp:rw,nosuid,size=128m','--env','PYTHONDONTWRITEBYTECODE=1','--mount',f'type=bind,src={t},dst=/candidate,readonly','--mount',f'type=bind,src={D/"extract.py"},dst=/audit/extract.py,readonly','--mount',f'type=bind,src={export},dst=/out','--workdir','/candidate','--entrypoint','python3',IMAGE,'/audit/extract.py','/candidate/solve.py',str(epsilon),'/out/matrix.npz']
        try:r=subprocess.run(cmd,capture_output=True,text=True,timeout=45)
        except BaseException:
            subprocess.run(['docker','kill',name],capture_output=True)
            raise
        out.with_suffix('.log').write_text(r.stdout+r.stderr)
        if r.returncode:raise RuntimeError('matrix capture failed: '+(r.stderr+r.stdout)[-1200:])
        import shutil
        for suffix in ('','.json'):
            p=export/('matrix.npz'+suffix)
            if not p.is_file() or p.is_symlink() or p.stat().st_size>32*1024*1024:raise RuntimeError('missing or oversized matrix export')
            shutil.copyfile(p,Path(str(out)+suffix))
    return Matrix(out)

def domain(P):
    dv=P['decision_variables'];lo=[];hi=[]
    for w in W:
        l,u=([dv['fixed'][w]]*2 if w in dv['fixed'] else dv['domains'][w]);lo.append(l);hi.append(u)
    return np.array(lo),np.array(hi)
def valid_q(P,q):
    lo,hi=domain(P)
    if np.any(q<lo-1e-7) or np.any(q>hi+1e-7) or sum(q)>P['decision_variables']['capacity_requested']+1e-7:return False
    e=P.get('experimental_extension')
    return not e or (sum(q[5:])<=e['group_capacity']+1e-7 and sum(q[5:]>e['regime_threshold']+1e-7)<=e['max_high_regimes'])
def points(P):
    lo,hi=domain(P);pts=[]
    def add(tag,q):
        q=np.array(q,float)
        if valid_q(P,q):pts.append((tag,q))
    for bits in itertools.product((0,1),repeat=7):add('corner',np.r_[lo[0],np.where(bits,hi[1:],lo[1:])])
    for x in P['pwl_functions']['own2_INJECT3']['nodes']:
        for dx in (-1e-4,0,1e-4):
            q=lo.copy();q[2]=80+20*x+dx;add('own_PWL_boundary',q)
    for x in P['pwl_functions']['Q2']['nodes']:
        for dx in (-1e-4,0,1e-4):
            q=lo.copy();extra=600+20*x+dx-sum(q)
            for i in (1,2,3,4,5,6,7):
                a=min(max(extra,0),hi[i]-q[i]);q[i]+=a;extra-=a
            if abs(extra)<1e-6:add('Q_PWL_boundary',q)
    if 'experimental_extension' in P:
        for v in itertools.product((89.9999,90,90.0001),repeat=3):
            q=lo.copy();q[5:]=v;add('N2_threshold',q)
        for v in ((100,100,100),(100.0001,100,100),(118.35,90,91.65),(118.35,90,91.6501)):
            q=lo.copy();q[5:]=v;add('N2_group',q)
    # Deterministic interior probes and segment interiors, no campaign outputs.
    rng=np.random.default_rng(20261129)
    for i in range(32):add('interior',lo+rng.random(8)*(hi-lo))
    seen=set();out=[]
    for tag,q in pts:
        k=tuple(np.round(q,8))
        if k not in seen:seen.add(k);out.append((tag,q))
    return out

def selected_points(P,epsilon):
    """Fixed coverage budget, independent of candidate outcomes: six per tag."""
    om=oracle_module();groups={}
    for tag,q in points(P):
        if om.evaluate(P,q)['FWIT']<=epsilon-1e-3:groups.setdefault(tag,[]).append(q)
    out=[]
    for tag,qq in groups.items():
        for i in sorted(set(np.linspace(0,len(qq)-1,min(6,len(qq)),dtype=int))):out.append((tag,qq[i]))
    return out[:38]

def joined(a,b):
    j=copy.copy(a);j.n=a.n+b.n;j.c=np.r_[a.c,b.c];j.ig=np.r_[a.ig,b.ig];j.lb=np.r_[a.lb,b.lb];j.ub=np.r_[a.ub,b.ub]
    j.A=block_diag((a.A,b.A),format='csr');j.lo=np.r_[a.lo,b.lo];j.hi=np.r_[a.hi,b.hi]
    rows=[]
    for (x,c),(y,d) in zip(a.group('q'),b.group('q')):rows.append((np.r_[x,-y],d-c,d-c))
    j.A=vstack([j.A,csr_matrix([r[0] for r in rows])],format='csr');j.lo=np.r_[j.lo,[r[1] for r in rows]];j.hi=np.r_[j.hi,[r[2] for r in rows]]
    return j

def assess(m,P,epsilon,point_suite=None,global_graph=True):
    out={k:{'status':'INSUFFICIENT','checks':[]} for k in CRITERIA};om=oracle_module()
    def record(k,label,res,value=None,witness=None):
        d={'test':label,'solver_status':int(res.status),'message':str(res.message),'value':value}
        if witness is not None:d['witness']=witness
        out[k]['checks'].append(d)
    def bound(k,label,a,b,upper):
        res=m.solve(-a)
        v=None if res.x is None else float(a@res.x+b)
        witness=None
        if v is not None and v>upper+1e-5 and m.certified_primal(res.x):
            out[k]['status']='FAIL';witness={'q':m.values('q',res.x),'r':m.values('r',res.x),'bound':upper,'captured_primal_certificate':m.certificate(res.x)}
        record(k,label,res,v,witness)
    try:q=m.group('q');r=m.group('r')
    except (KeyError,ValueError,IndexError) as e:
        return {'criteria':out,'global':'INSUFFICIENT','mapping_error':str(e)}
    lo,hi=domain(P)
    for i,((a,b),l,u) in enumerate(zip(q,lo,hi)):
        bound('domains',W[i]+'_upper',a,b,u);bound('domains',W[i]+'_lower',-a,-b,-l)
    aq=sum((a for a,b in q),np.zeros(m.n));bq=sum(b for a,b in q)
    bound('capacity','max_requested',aq,bq,P['decision_variables']['capacity_requested'])
    fw=P['layer2']['FWIT']['coefficients'];ar=sum((a for a,b in r),np.zeros(m.n));br=sum(b for a,b in r)
    af=ar*fw['Z']/20;bf=fw['intercept']+fw['Z']*(br-600)/20
    bound('fwit','max_FWIT',af,bf,epsilon)
    if 'experimental_extension' in P:
        ext=P['experimental_extension'];ag=sum((a for a,b in q[5:]),np.zeros(m.n));bg=sum(b for a,b in q[5:])
        bound('n2_group','max_group',ag,bg,ext['group_capacity'])
        rows=[(a,ext['regime_threshold']+1e-4-b,np.inf) for a,b in q[5:]]
        res=m.solve(rows=rows);record('n2_cardinality','all_three_strictly_high',res)
        if res.x is not None and m.certified_primal(res.x):
            out['n2_cardinality']['status']='FAIL';out['n2_cardinality']['checks'][-1]['witness']={'q':m.values('q',res.x),'captured_primal_certificate':m.certificate(res.x)}
        regime_key=next((k for k in ('regimes','regime','y') if all(w in m.obs.get(k,{}) for w in W[5:])),None)
        if regime_key:
            for w,(qa,qb) in zip(W[5:],q[5:]):
                ya,yb=m.vec(m.obs[regime_key][w])
                for y in (0,1):
                    rows=[(ya,y-yb,y-yb)]
                    c=qa if y else -qa;res=m.solve(c,rows)
                    val=None if res.x is None else float(qa@res.x+qb)
                    record('n2_regimes',w+'_y='+str(y),res,val)
                    if val is not None and m.certified_primal(res.x) and abs(float(ya@res.x+yb)-y)<=1e-6 and ((y==0 and val>90+1e-5) or (y==1 and val<90-1e-5)):
                        out['n2_regimes']['status']='FAIL';out['n2_regimes']['checks'][-1]['witness']={'q':m.values('q',res.x),'regime':y,'captured_primal_certificate':m.certificate(res.x)}
        else:out['n2_regimes']['reason']='No verified mapping for three regime observables; q projection tested separately.'
    else:
        for k in ('n2_regimes','n2_cardinality','n2_group'):out[k]['status']='NA'
    # Completeness probes use public independent numerical evaluator, never known optima.
    pp=points(P) if point_suite is None else point_suite
    admitted=[]
    for tag,p in pp:
        ev=om.evaluate(P,p);rows=[(a,float(v-b),float(v-b)) for (a,b),v in zip(q,p)]
        rows += [(a,float(v-b),float(v-b)) for (a,b),v in zip(r,ev['r'])]
        res=m.solve(rows=rows)
        if res.status==0 and m.certified_primal(res.x):
            actual_q=np.asarray(m.values('q',res.x));actual_r=np.asarray(m.values('r',res.x))
            if np.max(np.abs(actual_q-p))<=1e-6 and np.max(np.abs(actual_r-ev['r']))<=1e-6:
                actual=om.evaluate(P,actual_q)
                if valid_q(P,actual_q) and actual['FWIT']<=epsilon+1e-3 and np.max(np.abs(actual_r-actual['r']))<=1e-4:
                    admitted.append((float(actual['FOPT']),actual_q.tolist(),res.x.copy()))
        if res.status!=0:
            k='big_m';record(k,'admit_public_graph_'+tag,res,None,{'q':p.tolist(),'r':ev['r'].tolist()})
            if res.status==2:out[k]['status']='FAIL';out[k]['reason']='Valid graph point excluded; cause may be Big-M, clipping, PWL, domains or another extra constraint; not localized.'
        # Store coverage for successful probes compactly, individual points in suite.json.
    out['big_m']['points_attempted']=len(pp)
    out['big_m']['points_admitted']=len(pp)-len(out['big_m']['checks'])
    if global_graph:
        ref=canonical(P,epsilon);j=joined(m,ref)
        for i,((a,b),(c,d)) in enumerate(zip(r,ref.group('r'))):
            dif=np.r_[a,-c];constant=b-d
            for sign in (-1,1):
                res=j.solve(-sign*dif,limit=0.5);v=None if res.x is None else float(sign*(dif@res.x+constant))
                witness=None
                if v is not None and v>1e-5 and m.certified_primal(res.x[:m.n]) and ref.certified_primal(res.x[m.n:]):
                    out['clipping']['status']='FAIL';witness={'q':m.values('q',res.x[:m.n]),'candidate_r':m.values('r',res.x[:m.n]),'reference_r':ref.values('r',res.x[m.n:]),'captured_primal_certificate':m.certificate(res.x[:m.n]),'reference_primal_certificate':ref.certificate(res.x[m.n:])}
                record('clipping',f'global_graph_r{i+1}_sign{sign}',res,v,witness)
        for p in m.meta.get('pwl',[]):
            matches=[x for x in ref.meta.get('pwl',[]) if x['nodes']==p['nodes'] and x['values']==p['values']]
            if not matches:continue
            a,b=m.vec(p['value']);c,d=ref.vec(matches[0]['value']);dif=np.r_[a,-c]
            for sign in (-1,1):
                res=j.solve(-sign*dif,limit=0.5);v=None if res.x is None else float(sign*(dif@res.x+b-d))
                record('pwl_sos2','global_interpolant_'+str(len(p['nodes']))+'_'+str(sign),res,v)
                if v is not None and v>1e-5 and m.certified_primal(res.x[:m.n]) and ref.certified_primal(res.x[m.n:]):out['pwl_sos2']['status']='FAIL';out['pwl_sos2']['checks'][-1]['witness']={'q':m.values('q',res.x[:m.n]),'candidate_value':float(a@res.x[:m.n]+b),'reference_value':float(c@res.x[m.n:]+d),'captured_primal_certificate':m.certificate(res.x[:m.n]),'reference_primal_certificate':ref.certificate(res.x[m.n:])}
        # A positive affine change of objective represents the same optimization.
        anchors=[]
        for sign in (-1,1):
            res=j.solve(np.r_[np.zeros(m.n),sign*ref.c],limit=0.5)
            if res.x is not None:anchors.append((float(-m.c@res.x[:m.n]),float(-ref.c@res.x[m.n:])))
        scale=None
        # Identical captured graph/ordering certifies direct proportionality of c.
        same_layout=(m.n==ref.n and m.A.shape==ref.A.shape and np.array_equal(m.ig,ref.ig)
                     and np.allclose(m.lb,ref.lb) and np.allclose(m.ub,ref.ub)
                     and np.allclose(m.lo,ref.lo) and np.allclose(m.hi,ref.hi)
                     and (m.A-ref.A).nnz==0)
        if same_layout and np.dot(ref.c,ref.c)>0:
            ratio=float(np.dot(m.c,ref.c)/np.dot(ref.c,ref.c))
            if np.allclose(m.c,ratio*ref.c,rtol=1e-9,atol=1e-8):scale=ratio
        if scale is None and len(anchors)==2 and abs(anchors[1][1]-anchors[0][1])>1e-5:
            scale=(anchors[1][0]-anchors[0][0])/(anchors[1][1]-anchors[0][1])
        out['objective']['positive_scale']=scale
        if scale is None:
            out['objective']['reason']='Insufficient distinct feasible anchors to identify an admissible positive objective scale. No default scale or FAIL inferred.'
        else:
            dif=np.r_[-m.c,scale*ref.c];extrema=[]
            for sign in (-1,1):
                res=j.solve(-sign*dif,limit=1.0);v=None if res.x is None else float(dif@res.x)
                witness=None if res.x is None else {'q':m.values('q',res.x[:m.n]),'candidate_score':float(-m.c@res.x[:m.n]),'reference_score':float(-ref.c@res.x[m.n:])}
                record('objective','global_objective_difference_'+str(sign),res,v,witness)
                extrema.append(v)
            if scale<=0 or (all(v is not None for v in extrema) and abs(extrema[0]-extrema[1])>0.05):
                out['objective']['affine_diagnostic']='Different auxiliary objective values are inconclusive; an exact hypograph objective is allowed.'
        # Only a captured optimum worse in public FOPT than another admitted point
        # establishes an objective counterexample. Auxiliary freedom alone does not.
        opt=m.solve(m.c,limit=5.0)
        record('objective','optimize_actual_captured_objective',opt)
        if opt.status==0 and m.certified_primal(opt.x) and admitted:
            qopt=np.asarray(m.values('q',opt.x));ropt=np.asarray(m.values('r',opt.x))
            try:
                evopt=om.evaluate(P,qopt);valid=(valid_q(P,qopt) and evopt['FWIT']<=epsilon+1e-3 and np.max(np.abs(ropt-evopt['r']))<=1e-4)
                best=max(admitted,key=lambda t:t[0])
                if valid and best[0]>evopt['FOPT']+1.0:
                    out['objective']['status']='FAIL'
                    out['objective']['reason']='Actual captured objective reached a proven optimum whose public FOPT is worse than another captured-feasible public point.'
                    out['objective']['counterexample']={'optimal_captured_q':qopt.tolist(),'optimal_public_FOPT':float(evopt['FOPT']),'better_admitted_q':best[1],'better_public_FOPT':best[0],'epsilon':epsilon,'solver_status':int(opt.status),'mip_gap':float(getattr(opt,'mip_gap',0)),'optimal_primal_certificate':m.certificate(opt.x),'better_point_primal_certificate':m.certificate(best[2])}
            except (AssertionError,ValueError):pass
        out['pwl_sos2']['reason']='Mapped interpolation values tested globally on joined public graph; unavailable interpolant mappings, reverse inclusion and harmless auxiliary freedom require complementary review. No syntax requirement for SOS2.'
    for k,v in out.items():
        if v['status']=='INSUFFICIENT':v.setdefault('reason','No violation found is not completeness proof; evaluate extra constraints, unavailable mappings, timeout bounds and formulation.md/model.json consistency.')
        if k in ('domains','capacity','fwit','n2_group') and v['status']=='INSUFFICIENT' and v['checks'] and all(t['solver_status']==0 for t in v['checks']):
            v['status']='VERIFIED_ONE_WAY';v['reason']='All captured-model feasible points satisfy tested bound, within numerical tolerance; reverse inclusion remains unproved.'
    return {'criteria':out,'global':'FAIL' if any(v['status']=='FAIL' for v in out.values()) else 'INSUFFICIENT','global_PASS_allowed':False}

def cases():
    for d in sorted((ROOT/'PACOTE_CEGO_P2_V3').glob('P2V3-C*')):yield 'N0',d.name,d/'solve.py',ROOT/'shared/problema_p2_public.json'
    groups={'N1':[],'N2':[]}
    for d in sorted((B/'pacote_cego').glob('C*')):
        p=d/'problem.json'
        if p.exists():groups['N2' if 'experimental_extension' in load(p) else 'N1'].append((d,p))
    for level in ('N1','N2'):
        for d,p in groups[level]:
            # The displayed source is masked for human review, not executable evidence.
            ledger=load(B/'mascaramento_privado'/f'{d.name}.json')['raw']
            matches=[]
            for work in (B/'runs').glob('*/work'):
                if all((work/k).is_file() and sha(work/k)==h for k,h in ledger.items()):matches.append(work)
            if len(matches)!=1:raise RuntimeError('Raw source hash lookup is ambiguous: '+d.name)
            yield level,d.name,matches[0]/'solve.py',p

def run(level):
    frozen=load(D/'FREEZE.json')
    for p,h in frozen['code_and_protocol'].items():assert sha(D/p)==h,'Frozen file changed: '+p
    for lev,cid,src,problem in cases():
        if lev!=level:continue
        dest=D/'results'/lev/(cid+'.json')
        if dest.exists():continue
        P=load(problem);epsilon=P['optimization']['epsilon_candidates'][-1]['epsilon_FWIT']
        try:
            m=extract_candidate(src,problem,epsilon,D/'matrices'/lev/cid/'wide.npz')
            public_points=selected_points(P,epsilon)
            ans=assess(m,P,epsilon,public_points)
            # Audit actual epsilon constraints at all five original budgets.
            ans['budget_by_policy']=[]
            for e in P['optimization']['epsilon_candidates']:
                ee=e['epsilon_FWIT']
                matrix_file='wide.npz' if ee==epsilon else e['policy']+'.npz'
                mm=m if ee==epsilon else extract_candidate(src,problem,ee,D/'matrices'/lev/cid/matrix_file)
                rr=mm.group('r');fw=P['layer2']['FWIT']['coefficients'];a=sum((a for a,b in rr),np.zeros(mm.n))*fw['Z']/20;b=fw['intercept']+fw['Z']*(sum(b for a,b in rr)-600)/20
                res=mm.solve(-a);v=None if res.x is None else float(a@res.x+b)
                ans['budget_by_policy'].append({'policy':e['policy'],'epsilon':ee,'max_FWIT':v,'solver_status':int(res.status),'q':None if res.x is None else mm.values('q',res.x),'captured_primal_certificate':None if res.x is None else mm.certificate(res.x),'matrix_file':matrix_file})
                if v is not None and v>ee+0.05 and mm.certified_primal(res.x):ans['criteria']['fwit']['status']='FAIL';ans['global']='FAIL'
            ans.update({'candidate_id':cid,'campaign':lev,'condition':'SEALED','source_sha256':sha(src),'problem_sha256':sha(problem),'freeze_sha256':sha(D/'FREEZE.json'),'post_hoc':True})
        except Exception as e:ans={'candidate_id':cid,'campaign':lev,'global':'INSUFFICIENT','error':str(e),'criteria':{k:{'status':'INSUFFICIENT','reason':'Extraction/execution failed'} for k in CRITERIA}}
        ans.update({'condition':'SEALED','source_sha256':sha(src),'problem_sha256':sha(problem),'freeze_sha256':sha(D/'FREEZE.json'),'post_hoc':True,'principal_promotion_requires_independently_verified_mapping':True,'graph_epsilon':epsilon,'global_PASS_allowed':False})
        write(dest,ans);print(lev,cid,ans['global'],flush=True)

def summarize():
    import csv,collections
    rows=[]
    for lev,cid,src,problem in cases():
        p=D/'results'/lev/(cid+'.json');r=load(p) if p.exists() else {}
        rows.append({'campaign':lev,'candidate':cid,'condition':'SEALED','global':r.get('global','NOT_RUN'),**{k:r.get('criteria',{}).get(k,{}).get('status','NOT_RUN') for k in CRITERIA}})
    with (D/'COMPARACAO.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    summary={lev:{k:dict(collections.Counter(r[k] for r in rows if r['campaign']==lev)) for k in ['global']+CRITERIA} for lev in ('N0','N1','N2')}
    write(D/'RESUMO.json',summary);print(json.dumps(summary,indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('action',choices=['run','summary']);ap.add_argument('--level',choices=['N0','N1','N2']);a=ap.parse_args()
    if a.action=='run':run(a.level)
    else:summarize()
