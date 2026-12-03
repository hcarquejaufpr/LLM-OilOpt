#!/usr/bin/env python3
"""Audit and consolidate P2-E1 outputs only. Never fits surrogates and never reads E2 outputs."""
import csv,hashlib,json
from pathlib import Path

HERE=Path(__file__).resolve().parent
MANIFEST=HERE/'MATRIZ_P2_E1_E2.csv';CASES=HERE/'cases';STATUS=HERE/'status_p2_e1.json'
ROLE='E1_CALIBRACAO_OFAT';BASE_FOPT=502965.625;BASE_FWIT=2272558.0

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    rows=[r for r in csv.DictReader(MANIFEST.open()) if r['role']==ROLE]
    assert len(rows)==12
    st=json.loads(STATUS.read_text());assert st['state']=='complete' and st['completed']==12
    summary=[];wellrows=[];errors=[]
    for r in rows:
        cid=r['case_id'];case=CASES/cid
        m=json.loads((case/'metrics.json').read_text());rs=json.loads((case/'run_status.json').read_text());rec=json.loads((case/'staging_receipt.json').read_text())
        if m['id']!=cid or rs['id']!=cid or rec['id']!=cid: errors.append(cid+': ID divergente')
        if rs.get('exit_code')!=0 or not rs.get('complete_outputs'): errors.append(cid+': execução incompleta')
        if rec['manifest_sha256']!=sha(MANIFEST): errors.append(cid+': manifesto divergente')
        for n,h in rec['inputs_sha256'].items():
            if sha(case/n)!=h: errors.append(cid+': input alterado '+n)
        out=(case/'logs/flow.stdout').read_text(errors='replace')
        if 'End of simulation' not in out: errors.append(cid+': término ausente')
        if abs(float(m['T_days'])-3600)>1e-6: errors.append(cid+': horizonte')
        qtotal=sum(float(r[f'INJECT{i}']) for i in range(1,9))
        summary.append({
          'case_id':cid,'changed_well':next(f'INJECT{i}' for i in (2,4,5) if float(r[f'INJECT{i}'])!=79.5),
          'changed_rate':next(float(r[f'INJECT{i}']) for i in (2,4,5) if float(r[f'INJECT{i}'])!=79.5),
          'Qtotal_requested':qtotal,'FOPT_final':m['FOPT_final'],'delta_FOPT_vs_base':m['FOPT_final']-BASE_FOPT,
          'FWIT_final':m['FWIT_final'],'delta_FWIT_vs_base':m['FWIT_final']-BASE_FWIT,
          'FWPT_final':m['FWPT_final'],'deficit_volume_total_m3':m['deficit_volume_total_m3']
        })
        for w,v in m['wells'].items():
            wellrows.append({'case_id':cid,'well':w,**v})
    def writecsv(path,data):
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    writecsv(HERE/'P2_E1_RESULTADOS.csv',summary);writecsv(HERE/'P2_E1_REQUESTED_VS_REALIZED.csv',wellrows)
    closing={
      'integrity':'OK' if not errors else 'NAO_OK','expected_cases':12,'completed_cases':len(summary),'errors':errors,
      'manifest_sha256':sha(MANIFEST),
      'reserved_e2_outputs_checked':False,
      'reserved_e2_executed_by_this_pipeline':False
    }
    (HERE/'P2_E1_FECHAMENTO.json').write_text(json.dumps(closing,indent=2,ensure_ascii=False)+'\n')
    lines=['# Relatório de execução P2-E1','',f'Integridade: **{closing["integrity"]}**; {len(summary)}/12 casos consolidados.','',
           'Esta consolidação não ajusta FOPT/FWIT, não seleciona surrogate e não lê resultados P2-E2.','',
           '|Caso|Poço alterado|q|Qtotal|FOPT|ΔFOPT|FWIT|ΔFWIT|','|---|---|---:|---:|---:|---:|---:|---:|']
    for x in summary:
        lines.append(f"|{x['case_id']}|{x['changed_well']}|{x['changed_rate']:.1f}|{x['Qtotal_requested']:.1f}|{x['FOPT_final']:.3f}|{x['delta_FOPT_vs_base']:+.3f}|{x['FWIT_final']:.3f}|{x['delta_FWIT_vs_base']:+.3f}|")
    if errors: lines+=['','## Erros']+['- '+e for e in errors]
    (HERE/'P2_E1_RELATORIO_EXECUCAO.md').write_text('\n'.join(lines)+'\n')
    print(json.dumps(closing,ensure_ascii=False))

if __name__=='__main__': main()
