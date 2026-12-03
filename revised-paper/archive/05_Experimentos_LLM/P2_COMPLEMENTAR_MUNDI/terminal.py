#!/usr/bin/env python3
"""Unattended collection plus deterministic public triage; never creates extra LLM sessions."""
import argparse,subprocess,sys
from campanha import B,read,gate,log

def call(script,*args):subprocess.run([sys.executable,str(B/script),*args],check=True)
def postprocess():
 gate()
 if not (B/'pacote_cego').exists():call('campanha.py','blind')
 call('m1_automatico.py')
 pending=read(B/'pendencias_m1.json')['pending_candidate_ids']
 if pending:
  log(f'COLETA ENCERRADA: {len(pending)} fichas M1 inconclusivas aguardam revisão cega; não abrir referências para esse revisor.')
  return 2
 call('campanha.py','freeze-m1');call('avaliar_numericamente.py');call('campanha.py','consolidate');return 0
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('action',choices=['run','resume','consolidate']);x=a.parse_args()
 if x.action in ['run','resume']:
  gate()
  call('ajustes_revisao/consultar_limites.py')
  q=read(B/'ajustes_revisao/limites_utilizacao.json')
  if q.get('status')!='AVAILABLE' or q.get('ordinaryUsageAllowed') is False or q.get('spendControlReached') or any((q.get(k) or {}).get('usedPercent',0)>=100 for k in ['primary','secondary']):raise SystemExit('Limites indisponíveis/atingidos: nenhuma sessão iniciada')
  call('campanha.py',x.action)
 sys.exit(postprocess())
