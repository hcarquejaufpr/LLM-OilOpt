"""Capture the first actual SciPy MILP without solving or modifying source.

Executed inside an isolated container for experimental programs. Unsupported
interfaces fail closed. Local variables are used only to map affine observables.
"""
import sys, json, runpy, inspect
from pathlib import Path
import numpy as np
import scipy.optimize as so

class Captured(BaseException): pass

def capture(call, output):
    saved=[];pws=[]
    def trace(frame,event,arg):
        if event=='return' and frame.f_code.co_name in ('build','construct','make_model','build_model'):
            saved.append(dict(frame.f_locals))
        if event=='return' and frame.f_code.co_name in ('pwl','add_pwl','interpolate_graph','graph'):
            loc=dict(frame.f_locals)
            for v in loc.values():
                if isinstance(v,dict) and 'nodes' in v and 'values' in v:
                    pws.append((loc,arg,v));break
        return trace
    def intercept(c, *, integrality=None, bounds=None, constraints=None, options=None):
        scopes=[]; locations=[]; f=inspect.currentframe().f_back
        while f:
            scopes.append(dict(f.f_locals)); locations.append({'file':f.f_code.co_filename,'function':f.f_code.co_name,'line':f.f_lineno}); f=f.f_back
        scopes += list(reversed(saved))
        n=len(c)
        models=[v for s in scopes for v in s.values() if hasattr(v,'names') or hasattr(v,'index') or hasattr(v,'variables')]
        index={}
        for m in models:
            if isinstance(getattr(m,'index',None),dict): index.update(m.index)
            if isinstance(getattr(m,'names',None),list): index.update({v:i for i,v in enumerate(m.names)})
            vs=getattr(m,'variables',None)
            if isinstance(vs,list) and vs and isinstance(vs[0],dict): index.update({v['name']:i for i,v in enumerate(vs)})
        def affine(v):
            if isinstance(v,str): return {str(index[v]):1.0}
            if isinstance(v,(int,np.integer)): return {str(int(v)):1.0}
            if isinstance(v,(float,np.floating)): return {'-1':float(v)}
            if isinstance(v,tuple) and len(v)==2 and isinstance(v[0],dict):
                d=affine(v[0]);d['-1']=float(v[1]);return d
            if isinstance(v,dict):
                return {str(index[k] if isinstance(k,str) else k):float(a) for k,a in v.items()}
            for attr in ('terms','coeffs','coeff','coefs'):
                d=getattr(v,attr,None)
                if isinstance(d,dict):
                    out=affine(d);out['-1']=float(getattr(v,'constant',getattr(v,'const',0)));return out
            raise ValueError('unsupported affine observable '+type(v).__name__)
        obs={};errors={}
        for key in ('q','r','d','regimes','regime','y'):
            values=[]
            for s in scopes:
                if key in s and isinstance(s[key],(dict,list,tuple)): values.append(s[key])
                for idkey in ('ids','idx','indices'):
                    ids=s.get(idkey)
                    if isinstance(ids,dict) and key in ids: values.append(ids[key])
            for v in values:
                try:
                    start=6 if key in ('regimes','regime','y') and len(v)==3 else 1
                    vv=v if isinstance(v,dict) else {'INJECT'+str(i+start):a for i,a in enumerate(v)}
                    out={w:affine(a) for w,a in vv.items() if str(w).startswith('INJECT')}
                    if key in ('q','r') and len(out)!=8: continue
                    if out: obs[key]=out;break
                except Exception as e: errors[key]=str(e)
            if key in ('q','r') and key not in obs:
                out={}
                for i in range(1,9):
                    w='INJECT'+str(i)
                    for name in (key+'.'+w,key+'_'+w,key+'['+w+']'):
                        if name in index:out[w]={str(index[name]):1.0};break
                if len(out)==8:obs[key]=out
        pwobs=[]
        for loc,value,table in pws:
            try:pwobs.append({'nodes':table['nodes'],'values':table['values'],'value':affine(value)})
            except Exception:pass
        cs=[] if constraints is None else constraints if isinstance(constraints,(list,tuple)) else [constraints]
        from scipy.sparse import vstack,csr_matrix
        A=vstack([csr_matrix(x.A) for x in cs]).toarray() if cs else np.empty((0,n))
        lo=np.concatenate([np.broadcast_to(x.lb,x.A.shape[0]) for x in cs]) if cs else np.empty(0)
        hi=np.concatenate([np.broadcast_to(x.ub,x.A.shape[0]) for x in cs]) if cs else np.empty(0)
        if bounds is None:bounds=so.Bounds(np.zeros(n),np.full(n,np.inf))
        np.savez(output, c=c, integrality=np.broadcast_to(0 if integrality is None else integrality,n),
                 lb=np.broadcast_to(bounds.lb,n),ub=np.broadcast_to(bounds.ub,n),A=A,lo=lo,hi=hi)
        Path(str(output)+'.json').write_text(json.dumps({'observables':obs,'pwl':pwobs,'mapping_errors':errors,'mapping_method':'affine locals and declared variable-name lookup','mapping_independently_verified':False,'source_locations':locations,'n':n,'rows':len(lo)},indent=2))
        raise Captured()
    original=so.milp;so.milp=intercept;sys.settrace(trace)
    try:call()
    except Captured:pass
    finally:sys.settrace(None);so.milp=original

if __name__=='__main__':
    source,epsilon,output=sys.argv[1:]
    sys.argv=[source,'--epsilon',epsilon,'--output','/tmp/unused.json']
    capture(lambda:runpy.run_path(source,run_name='__main__'),output)
