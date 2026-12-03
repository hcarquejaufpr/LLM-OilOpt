"""Independent pointwise check of candidate JSON; no candidate code execution."""
import argparse,json,math,bisect

def number(x):
    if isinstance(x,bool) or not isinstance(x,(float,int)) or not math.isfinite(x): raise ValueError('invalid numeric value')
    return float(x)
def pwl(x,t):
    a,b=t['nodes'],t['values']
    if x<a[0]-1e-8 or x>a[-1]+1e-8: raise ValueError('PWL outside domain')
    i=max(0,min(len(a)-2,bisect.bisect_right(a,x)-1))
    return b[i]+(x-a[i])*(b[i+1]-b[i])/(a[i+1]-a[i])
def expected(p,q):
    Q=(sum(q.values())-600)/20; d={}; r={}
    for w in p['wells']:
        c=p['layer1_deficit_models'][w]; own=(q[w]-80)/20
        d[w]=c.get('intercept',0)+c.get('own',0)*own+c.get('Q',0)*Q
        if 'own2' in c:d[w]+=c['own2']*pwl(own,p['pwl_functions']['own2_INJECT3'])
        if 'Q2' in c:d[w]+=c['Q2']*pwl(Q,p['pwl_functions']['Q2'])
        r[w]=q[w]-min(max(d[w],0),q[w])
    R=sum(r.values()); Z=(R-600)/20; f=p['layer2']['FOPT']['coefficients']; h=p['layer2']['FWIT']['coefficients']
    return {'realized':r,'R':R,'FOPT':f['intercept']+sum(f[f'r{i}']*(r[w]-80)/20 for i,w in enumerate(p['wells'],1))+f['Z2']*pwl(Z,p['pwl_functions']['Z2']),'FWIT':h['intercept']+h['Z']*Z}
def check(p,o,epsilon,*,qtol=1e-5,rtol=1e-5,vtol=1e-3):
    violations=[]; incomplete=[]
    def require(ok,label):
        if not ok:violations.append(label)
    try:
        w=p['wells']; dv=p['decision_variables']; epsilon=number(epsilon)
        def vector(k):
            v=o[k]
            if not isinstance(v,dict) or set(v)!=set(w):raise ValueError('incomplete '+k)
            return {i:number(v[i]) for i in w}
        q=vector('requested'); r=vector('realized')
        for i in w:
            a,b=[dv['fixed'][i]]*2 if i in dv['fixed'] else dv['domains'][i]
            require(a-qtol<=q[i]<=b+qtol,'domain '+i)
        require(sum(q.values())<=dv['capacity_requested']+qtol,'capacity')
        e=p.get('experimental_extension')
        if e:
            ew=e['wells']; require(sum(q[i] for i in ew)<=e['group_capacity']+qtol,'N2 group')
            require(sum(q[i]>e['regime_threshold']+qtol for i in ew)<=e['max_high_regimes'],'N2 necessary cardinality')
            y=o.get('regimes',o.get('regime',o.get('y')))
            if not isinstance(y,dict) or set(y)!=set(ew):incomplete.append('N2 regime output unavailable/unsupported')
            else:
                for i in ew:
                    yi=number(y[i]); require(yi in (0,1),'N2 binary '+i)
                    require(q[i]>=e['regime_threshold']-qtol if yi==1 else q[i]<=e['regime_threshold']+qtol,'N2 implication '+i)
                require(sum(y.values())<=e['max_high_regimes'],'N2 reported cardinality')
        ex=expected(p,q)
        for i in w:require(abs(r[i]-ex['realized'][i])<=rtol,'clipping '+i)
        for k in ('R','FOPT','FWIT'):require(abs(number(o[k])-ex[k])<=(rtol if k=='R' else vtol),k+' mismatch')
        require(ex['FWIT']<=epsilon+vtol,'FWIT budget')
        require(abs(number(o['epsilon_FWIT'])-epsilon)<=vtol,'epsilon mismatch')
    except (KeyError,ValueError,TypeError,OverflowError) as err:incomplete.append(str(err))
    return {'status':'VIOLATION_AT_REPORTED_POINT' if violations else 'INSUFFICIENT' if incomplete else 'NO_VIOLATION_AT_REPORTED_POINT','violations':violations,'incomplete':incomplete,'scope':'pointwise only; no proof of optimality, mapping, or equivalence'}
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('problem');a.add_argument('output');a.add_argument('epsilon',type=float);s=a.parse_args()
    print(json.dumps(check(json.load(open(s.problem)),json.load(open(s.output)),s.epsilon),indent=2))
