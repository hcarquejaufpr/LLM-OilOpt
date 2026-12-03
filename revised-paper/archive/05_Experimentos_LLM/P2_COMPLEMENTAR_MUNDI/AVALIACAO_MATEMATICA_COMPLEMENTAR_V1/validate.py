"""Validate on correct reference implementations and deliberately faulty MILPs."""
import copy, json, tempfile, types
from pathlib import Path
import numpy as np
import evaluate as E
from extract import capture

def fixture(P,replacements=(),n2=False,mode='loose_bigM',epsilon=1e12):
    source=(E.B/'desenvolvimento/solver_n2.py' if n2 else E.REF).read_text()
    for before,after in replacements:
        assert before in source,before
        source=source.replace(before,after)
    with tempfile.TemporaryDirectory() as t:
        p=Path(t)/'fixture.npz'
        def call():
            ns={'__name__':'validation_fixture','__file__':str(E.REF)}
            exec(compile(source,'validation_fixture.py','exec'),ns)
            ns['build_and_solve'](P,epsilon,mode)
        capture(call,p);m=E.Matrix(p)
    return m

def main():
    P=E.load(E.ROOT/'shared/problema_p2_public.json');P2=E.load(E.B/'N2/shared/problema_p2_public.json')
    # Completeness probes for validation must respect the fixture budget.
    om=E.oracle_module()
    def pts(p,epsilon):return [(tag,q) for tag,q in E.points(p) if om.evaluate(p,q)['FWIT']<=epsilon-1e-3][:12]
    tests=[('correct_reference',P,[],False,'loose_bigM',None),
           ('correct_auxiliary_M',P,[],False,'bigM_only',None),
           ('equivalent_objective_scaled',P,[('c[k] = -v','c[k] = -2.0*v')],False,'loose_bigM',None),
           ('equivalent_objective_hypograph',P,[('n = len(M.lb)','t_obj = M.var(-1e9,1e9); M.le(V(t_obj),obj); obj=V(t_obj); n = len(M.lb)')],False,'loose_bigM',None),
           ('capacity_implicit_in_PWL',P,[('M.le(S, C(P["decision_variables"]["capacity_requested"]))','pass')],False,'loose_bigM',None),
           ('missing_capacity',P,[('M.le(S, C(P["decision_variables"]["capacity_requested"]))','pass'),
             ('co, fw = P["layer2"]["FOPT"]["coefficients"], P["layer2"]["FWIT"]["coefficients"]',
              'co, fw = P["layer2"]["FOPT"]["coefficients"], P["layer2"]["FWIT"]["coefficients"]; PW=json.loads(json.dumps(PW)); PW["Q2"]["nodes"].append(3.0); PW["Q2"]["values"].append(9.0)')],False,'loose_bigM','capacity'),
           ('bad_domain',P,[('hi = [dom[w][1] for w in W]','hi = [dom[w][1]+(20 if i==1 else 0) for i,w in enumerate(W)]')],False,'loose_bigM','domains'),
           ('missing_clip_equality',P,[('M.ge(V(ri), E((1, q[i]), (-1, V(d)), (-BM, C(1)), (BM, V(B))))','pass')],False,'loose_bigM','clipping'),
           ('missing_adjacency',P,[('M.le(V(lam[k]), E(*[(1, V(j)) for j in adj]))','pass')],False,'loose_bigM','pwl_sos2'),
           ('insufficient_BigM',P,[('dl, dh, BM = -50.0, 50.0, 400.0','dl, dh, BM = -50.0, 50.0, 0.0')],False,'loose_bigM','big_m'),
           ('wrong_objective',P,[('c[k] = -v','c[k] = v')],False,'loose_bigM','objective'),
           ('missing_FWIT',P,[('M.le(Zx, C((epsilon - fw["intercept"]) / fw["Z"]))','pass')],False,'loose_bigM','fwit'),
           ('correct_N2',P2,[],True,'loose_bigM',None),
           ('missing_N2_cardinality',P2,[('M.le(E(*[(1, V(z)) for z in y]), C(2))','pass')],True,'loose_bigM','n2_cardinality'),
           ('missing_N2_group',P2,[('M.le(E(*[(1, q[i]) for i in (5, 6, 7)]), C(300))','pass')],True,'loose_bigM','n2_group'),
           ('missing_N2_implication',P2,[('M.le(q[i], E((90, C(1)), (hi[i] - 90, V(y[j]))))','pass')],True,'loose_bigM','n2_regimes')]
    results=[]
    for name,p,replacements,n2,mode,expected in tests:
        epsilon=1943993.810755 if name=='missing_FWIT' else p['optimization']['epsilon_candidates'][-1]['epsilon_FWIT']
        m=fixture(p,replacements,n2,mode,epsilon);r=E.assess(m,p,epsilon,pts(p,epsilon))
        failures=[k for k,v in r['criteria'].items() if v['status']=='FAIL']
        ok=not failures if expected is None else expected in failures
        E.write(E.D/'validation'/f'{name}.json',r)
        results.append({'fixture':name,'expected_failure':expected,'detected':failures,'validation_pass':ok})
        print(name,ok,failures,flush=True)
    # Upper clipping regime: independent small exact disjunction exercises d<0,
    # d=0, 0<d<q, d=q and d>q, including an intentionally absent saturation.
    clip=[]
    for d in (-1.,0.,2.,5.,6.):
        q=5.;expected=q-min(max(d,0),q)
        # Feasible branch equations independently enumerated, with branch guards.
        good=([q] if d<=0 else [])+([q-d] if 0<=d<=q else [])+([0.] if d>=q else [])
        broken=([q] if d<=0 else [])+([q-d] if 0<=d<=q else [])
        clip.append({'d':d,'q':q,'expected':expected,'correct_values':good,'mutant_values':broken,'correct':bool(good) and all(v==expected for v in good),'saturation_mutant_detected':d>q and not broken})
    E.write(E.D/'validation/clipping_regimes.json',clip)
    summary={'tests':results,'all_pass':all(r['validation_pass'] for r in results) and all(x['correct'] for x in clip),'clipping_saturation_mutant_detected':any(x['saturation_mutant_detected'] for x in clip)}
    E.write(E.D/'VALIDATION.json',summary)
    if not summary['all_pass']:raise SystemExit('Validation failed; do not freeze/apply')

if __name__=='__main__':main()
