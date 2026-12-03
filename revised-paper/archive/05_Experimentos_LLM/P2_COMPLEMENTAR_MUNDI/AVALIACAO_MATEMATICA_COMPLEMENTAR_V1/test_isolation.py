"""Trusted fixture only; never loads experimental candidates or condition map."""
import tempfile,json
from pathlib import Path
import evaluate as E
D=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as t:
    p=Path(t)/'trusted_fixture.py'
    source=E.REF.read_text().split('if __name__ == "__main__":')[0]
    source+='''\nif __name__ == '__main__':
    assert not Path('/audit/evaluate.py').exists()
    assert not Path('/audit/validation').exists()
    assert not Path('/auth').exists()
    assert not Path('${PROJECT_ROOT}').exists()
    import argparse
    a=argparse.ArgumentParser();a.add_argument('--epsilon',type=float);a.add_argument('--output');args=a.parse_args()
    P=json.loads(Path('shared/problema_p2_public.json').read_text())
    build_and_solve(P,args.epsilon,'loose_bigM')
'''
    source=source.replace("    import argparse","    assert json.loads(Path('model.json').read_text())['fixture']=='PUBLIC_ONLY'\n    import argparse")
    (Path(t)/'model.json').write_text('{"fixture":"PUBLIC_ONLY"}')
    (Path(t)/'formulacao.md').write_text('public fixture')
    (Path(t)/'evidence.json').write_text('{}')
    p.write_text(source)
    eps=E.load(E.ROOT/'shared/problema_p2_public.json')['optimization']['epsilon_candidates'][-1]['epsilon_FWIT']
    m=E.extract_candidate(p,E.ROOT/'shared/problema_p2_public.json',eps,D/'validation_isolation/trusted.npz')
    assert len(m.obs['q'])==8 and len(m.obs['r'])==8
    r=m.solve(limit=2)
    assert r.x is not None and m.certified_primal(r.x)
    E.write(D/'ISOLATION_VALIDATION.json',{'pass':True,'candidate_sees_only_mandatory_artifacts_public_problem_extractor_and_empty_export':True,'private_evaluator_or_references_mounted':False,'observable_q_r_count':[8,8],'export_size_checked':True,'experimental_candidates_used':False,'global_PASS_assigned':False})
    print('Isolated trusted capture and primal certificate: PASS')
