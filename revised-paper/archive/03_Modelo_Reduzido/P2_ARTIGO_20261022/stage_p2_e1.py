#!/usr/bin/env python3
"""Stage only the 12 authorized P2-E1 OPM cases. Never launches Flow or stages E2."""
import csv, hashlib, json, re
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
SOURCE=ROOT/'03_Modelo_Reduzido/OPM_NOVAS_SIMULACOES/EXECUCAO_UBUNTU_MILP_CANDIDATA_001'
MANIFEST=HERE/'MATRIZ_P2_E1_E2.csv'
CASES=HERE/'cases'
INPUTS=('EGG_MODEL_ECL.DATA','ACTIVE.INC','mDARCY.INC','SCHEDULE_NEW.INC')
ROLE='E1_CALIBRACAO_OFAT'
EXPECTED=12

def sha_bytes(b): return hashlib.sha256(b).hexdigest()
def sha_file(p): return sha_bytes(p.read_bytes())

def load_rows():
    rows=list(csv.DictReader(MANIFEST.open()))
    e1=[r for r in rows if r['role']==ROLE]
    e2=[r for r in rows if r['role']=='E2_TESTE_RESERVADO']
    assert len(e1)==EXPECTED and len(e2)==8
    assert len({r['case_id'] for r in rows})==len(rows)
    return e1,e2

def validate(rows):
    for r in rows:
        assert float(r['INJECT1'])==79.5
        total=sum(float(r[f'INJECT{i}']) for i in range(1,9))
        assert total<=636.0+1e-9,(r['case_id'],total)
        changed=[i for i in (2,4,5) if float(r[f'INJECT{i}'])!=79.5]
        assert len(changed)==1,(r['case_id'],changed)
        for i in (3,6,7,8):
            assert float(r[f'INJECT{i}'])==79.5,(r['case_id'],i)

def make_inputs(row):
    out={n:(SOURCE/n).read_bytes() for n in INPUTS}
    schedule=out['SCHEDULE_NEW.INC'].decode()
    for i in range(1,9):
        value=float(row[f'INJECT{i}'])
        pat=rf"('INJECT{i}'\s+'WATER'\s+'OPEN'\s+'RATE'\s+)[\d.]+"
        schedule,n=re.subn(pat,lambda m:m.group(1)+f'{value:.6f}',schedule)
        assert n==1,(row['case_id'],i,n)
    out['SCHEDULE_NEW.INC']=schedule.encode()
    return out

def main():
    if not MANIFEST.is_file(): raise FileNotFoundError(MANIFEST)
    for n in INPUTS:
        if not (SOURCE/n).is_file(): raise FileNotFoundError(SOURCE/n)
    e1,e2=load_rows();validate(e1)
    if CASES.exists(): raise FileExistsError('cases/ já existe; preservar e não sobrescrever')
    msha=sha_file(MANIFEST)
    for row in e1:
        case=CASES/row['case_id'];case.mkdir(parents=True)
        inputs=make_inputs(row)
        for n,b in inputs.items():(case/n).write_bytes(b)
        receipt={
          'id':row['case_id'],'role':row['role'],'manifest_sha256':msha,
          'source':str(SOURCE),
          'inputs_sha256':{n:sha_bytes(b) for n,b in inputs.items()}
        }
        (case/'staging_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    check={
      'staged_e1':len(e1),'reserved_e2_not_staged':len(e2),
      'e1_ids':[r['case_id'] for r in e1],
      'e2_ids':[r['case_id'] for r in e2],
      'manifest_sha256':msha,
      'source_sha256':{n:sha_file(SOURCE/n) for n in INPUTS}
    }
    (HERE/'P2_E1_STAGING.json').write_text(json.dumps(check,indent=2)+'\n')
    print(json.dumps(check))

if __name__=='__main__': main()
