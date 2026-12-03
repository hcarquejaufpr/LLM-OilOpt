#!/usr/bin/env python3
"""Validate and stage the fixed Stage 2 OPM matrix; never launches Flow."""
import csv, hashlib, json, re, shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[0]
ROOT = HERE.parents[1]
SOURCE = BASE / 'OPM_NOVAS_SIMULACOES/EXECUCAO_UBUNTU_MILP_CANDIDATA_001'
INPUTS = ('EGG_MODEL_ECL.DATA', 'ACTIVE.INC', 'mDARCY.INC', 'SCHEDULE_NEW.INC')
FIXED = 79.5
LIMITS = {i: (59.5, 139.5) for i in (3, 6, 7, 8)}
LIMITS[6] = (59.5, 118.35)
LIMITS[8] = (59.5, 112.5)
CAPACITY = 636.0

def sha_bytes(b): return hashlib.sha256(b).hexdigest()
def sha_file(p): return sha_bytes(p.read_bytes())

def build_rows():
    source = list(csv.DictReader((BASE/'revisao_calibracao/euler/setpoints_propostos.csv').open()))
    rows = []
    for row in source:
        if row['id'] not in {f'C{i:03d}' for i in range(14,45)}: continue
        rows.append({'id':row['id'], 'role':'TESTE_RESERVADO' if 37 <= int(row['id'][1:]) <= 44 else 'CALIBRACAO', **{f'q{i}':float(row[f'q{i}']) for i in range(1,9)}})
    for ident, q in [('A1',(115,59.5,70,70)),('A2',(70,90,70,70)),('A3',(70,70,115,59.5)),('A4',(70,70,70,90))]:
        vals={f'q{i}':FIXED for i in range(1,9)}
        for i,v in zip((3,6,7,8),q): vals[f'q{i}']=float(v)
        rows.append({'id':ident,'role':'CALIBRACAO',**vals})
    # Test set is executed last and cannot be used by any fit/selection in this runner.
    return [r for r in rows if r['role']=='CALIBRACAO'] + [r for r in rows if r['role']=='TESTE_RESERVADO']

def validate(rows):
    assert len(rows)==35 and len({r['id'] for r in rows})==35
    assert [r['id'] for r in rows if r['role']=='TESTE_RESERVADO']==[f'C{i:03d}' for i in range(37,45)]
    points=[]
    for r in rows:
        assert all(r[f'q{i}']==FIXED for i in (1,2,4,5)),r['id']
        q=tuple(r[f'q{i}'] for i in (3,6,7,8))
        assert q not in points, (r['id'],'duplicata')
        points.append(q)
        for i in (3,6,7,8):
            lo,hi=LIMITS[i]; assert lo<=r[f'q{i}']<=hi,(r['id'],i,r[f'q{i}'])
        total=sum(r[f'q{i}'] for i in range(1,9))
        assert 556<=total<=CAPACITY,(r['id'],total)
    expected={'A1':(115,59.5,70,70),'A2':(70,90,70,70),'A3':(70,70,115,59.5),'A4':(70,70,70,90)}
    for r in rows:
        if r['id'] in expected: assert tuple(r[f'q{i}'] for i in (3,6,7,8))==expected[r['id']]

def make_inputs(row):
    out={n:(SOURCE/n).read_bytes() for n in INPUTS}
    schedule=out['SCHEDULE_NEW.INC'].decode()
    for i in range(1,9):
        value=row[f'q{i}']
        pat=rf"('INJECT{i}'\s+'WATER'\s+'OPEN'\s+'RATE'\s+)[\d.]+"
        schedule,n=re.subn(pat,lambda m:m.group(1)+f'{value:.6f}',schedule)
        assert n==1,(row['id'],i,n)
    out['SCHEDULE_NEW.INC']=schedule.encode()
    return out

def main():
    rows=build_rows();validate(rows)
    manifest=HERE/'matriz_etapa2.csv'
    with manifest.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['id','role']+[f'q{i}' for i in range(1,9)]);w.writeheader();w.writerows(rows)
    if (HERE/'cases').exists(): raise FileExistsError('cases/ já existe; preservar e não sobrescrever')
    for row in rows:
        case=HERE/'cases'/row['id'];case.mkdir(parents=True)
        inputs=make_inputs(row)
        for n,b in inputs.items():(case/n).write_bytes(b)
        (case/'staging_receipt.json').write_text(json.dumps({'id':row['id'],'role':row['role'],'manifest_sha256':sha_file(manifest),'source':str(SOURCE),'inputs_sha256':{n:sha_bytes(b) for n,b in inputs.items()}},indent=2)+'\n')
    check={'cases':len(rows),'duplicates':0,'reserved_ids':[r['id'] for r in rows if r['role']=='TESTE_RESERVADO'],'reserved_last':True,'totals':{r['id']:sum(r[f'q{i}'] for i in range(1,9)) for r in rows},'manifest_sha256':sha_file(manifest),'source_sha256':{n:sha_file(SOURCE/n) for n in INPUTS}}
    (HERE/'validacao_matriz.json').write_text(json.dumps(check,indent=2)+'\n')
    print(json.dumps({'validated':35,'staged':35,'reserved':8,'manifest_sha256':check['manifest_sha256']}))

if __name__=='__main__':main()
