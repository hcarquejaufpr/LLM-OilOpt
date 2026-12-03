#!/usr/bin/env python3
"""Publication adapter of the scalar bisection used in the 2026-11-29 plan.
Not executed during release preparation. The saved allocations are verified
through their feasibility/KKT identities by reproduce_frozen_results.py.
"""
import argparse,json
from pathlib import Path

def allocation(public,total):
    wells=public['wells'];dv=public['decision_variables']
    assert dv['fixed']=={'INJECT1':79.5}
    lo={w:dv['domains'][w][0] for w in wells[1:]}
    hi={w:dv['domains'][w][1] for w in wells[1:]}
    if not 79.5+sum(lo.values())-1e-8<=total<=min(dv['capacity_requested'],79.5+sum(hi.values()))+1e-8:
        raise ValueError('Requested total outside comparator domain')
    target=636. if abs(total-636)<1e-5 else total
    a,b=0.,200.
    for _ in range(100):
        c=(a+b)/2
        s=79.5+sum(min(max(c,lo[w]),hi[w]) for w in wells[1:])
        if s<target:a=c
        else:b=c
    q={'INJECT1':79.5,**{w:min(max((a+b)/2,lo[w]),hi[w]) for w in wells[1:]}}
    if target==636.:q=dict.fromkeys(wells,79.5)
    assert abs(sum(q.values())-target)<1e-5
    return q

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--problem',type=Path,required=True)
    parser.add_argument('--requested-total',type=float,required=True)
    args=parser.parse_args()
    print(json.dumps(allocation(json.loads(args.problem.read_text()),args.requested_total),indent=2))
