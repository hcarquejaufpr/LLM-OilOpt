"""Somente planejamento de setpoints; nunca cria decks nem executa Flow."""
from pathlib import Path
import csv,json,itertools
import numpy as np
out=Path(__file__).parent
rows=[]
def add(stage,role,q):
    assert min(q)>=59.5 and sum(q)<=318+1e-10
    assert all(v<=u for v,u in zip(q,[140.25,118.35,147,112.5]))
    rows.append(dict(id=f'C{len(rows)+1:03d}',stage=stage,role=role,**{f'q{i}':v for i,v in zip([3,6,7,8],q)},q1=79.5,q2=79.5,q4=79.5,q5=79.5,total_livres=sum(q),total_campo=318+sum(q)))
add(1,'calibracao',[70]*4)
for j in range(4):
    for value in [59.5,79.5,100]:
        q=[70]*4;q[j]=value;add(1,'calibracao',q)
for i,j in itertools.combinations(range(4),2):
    for a,b in [(59.5,59.5),(79.5,79.5)]:
        q=[70]*4;q[i]=a;q[j]=b;add(2,'calibracao',q)
# Vertices de box historico intersectado com capacidade.
lo=[59.5]*4;up=[140.25,118.35,147,112.5];vertices=set()
for q in itertools.product(*zip(lo,up)):
    if sum(q)<=318+1e-9: vertices.add(tuple(q))
for free in range(4):
    other=[i for i in range(4) if i!=free]
    for values in itertools.product(*[(lo[i],up[i]) for i in other]):
        q=[0.0]*4
        for i,value in zip(other,values): q[i]=value
        q[free]=round(318-sum(values),8)
        if lo[free]-1e-9<=q[free]<=up[free]+1e-9:vertices.add(tuple(q))
for q in sorted(vertices): add('2b_vertices','calibracao',q)
for q in [[60,66,72,78],[76,80,84,78],[59.5,85,90,83.5],[95,60,70,80],[80,95,60,70],[70,65,95,75],[75,70,65,95],[77,77,77,77]]:
    add(3,'teste_reservado',q)
with (out/'setpoints_propostos.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def matrix(rs,interactions=False):
    q=np.array([[r[f'q{i}'] for i in [3,6,7,8]] for r in rs]);x=(q-70)/10
    a=np.c_[np.ones(len(q)),x,np.maximum(0,(q-79.5)/10)]
    if interactions:a=np.c_[a,*[x[:,i]*x[:,j] for i,j in itertools.combinations(range(4),2)]]
    return a
report={}
for label,rs in [('stage1',rows[:13]),('stage1_stage2',rows[:25]),('com_vertices',rows[:36])]:
    report[label]={}
    for typ,inter in [('hinge9',False),('hinge9_interacoes6',True)]:
        a=matrix(rs,inter);report[label][typ]={'n':len(rs),'p':a.shape[1],'rank':int(np.linalg.matrix_rank(a)),'condition_number_scaled':float(np.linalg.cond(a)) if np.isfinite(np.linalg.cond(a)) else None}
train={tuple(r[f'q{i}'] for i in [3,6,7,8]) for r in rows[:36]}
rectangles=[]
for i,j in itertools.combinations(range(4),2):
    for level in [59.5,79.5]:
        corners=[]
        for vi,vj in itertools.product([70,level],repeat=2):
            q=[70]*4;q[i]=vi;q[j]=vj;corners.append(tuple(q))
        rectangles.append(all(q in train for q in corners))
report['closed_rectangles_complete']=sum(rectangles)
report['all_vertices_in_train']=all(v in train for v in vertices)
report['train_test_disjoint']=not train.intersection(tuple(r[f'q{i}'] for i in [3,6,7,8]) for r in rows[36:])
report['n_unique_controls']=len({tuple(r[f'q{i}'] for i in [3,6,7,8]) for r in rows})
report['n_planned_setpoints']=len(rows)
report['n_vertices']=len(vertices)
report['knots_proposed']=[79.5]*4
(out/'verificacao_geometria.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
