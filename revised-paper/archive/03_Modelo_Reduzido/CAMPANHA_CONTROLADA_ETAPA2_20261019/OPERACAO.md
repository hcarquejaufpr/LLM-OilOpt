# Operação da Etapa 2

Matriz congelada em `matriz_etapa2.csv`; hash SHA256 registrado em `validacao_matriz.json` e em cada recibo de staging. `C037–C044` estão como `TESTE_RESERVADO` e são os últimos oito casos. O runner não ajusta modelos nem seleciona knots.

## Execução independente

Sessão tmux: `opm_etapa2_20261019`. Um runner sequencial executa um Flow por vez, com CPU lógica 3, `OMP_NUM_THREADS=1`, `nice -n 15`; C037–C044 só começam após os 27 casos de calibração/adaptativos.

Verificar a sessão: `tmux has-session -t opm_etapa2_20261019`.

Ver saída do runner: `tail -n 50 logs/campaign_runner.log`.

Ver caso atual e checkpoint: `cat status.json`.

Ver saída e erros do caso: `tail -n 50 cases/ID/logs/flow.stdout` e `tail -n 50 cases/ID/logs/flow.stderr`.

Ver resumo por injetor já concluído: `column -s, -t resultados_por_poco.csv | tail`.

## Recuperação

Se a sessão terminar com `paused_failure`/`paused_error`, não reiniciar a campanha às cegas. Consulte `status.json`, `events.jsonl`, `cases/ID/run_status.json` e os dois logs do ID indicado; confirme que não há Flow ativo. Preserve os outputs. Após corrigir a causa técnica, retome somente aquele ID:

```bash
cd ${PROJECT_ROOT}/03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019
tmux new-session -d -s opm_etapa2_20261019 "/usr/bin/python3 run_stage2.py --retry-case ID >> logs/campaign_runner.log 2>&1"
```

O runner arquiva apenas a tentativa incompleta do ID explicitamente indicado e não repete casos concluídos. Se a sessão/host reiniciar sem falha marcada, use o mesmo comando sem `--retry-case`; o checkpoint pula os casos completos e pausa diante de um caso incompleto para diagnóstico.

O checkpoint/status não deve ser removido. `metrics.json` por caso e `resultados_por_poco.csv` guardam setpoints, vazões realizadas finais, FOPT/FWIT/FWPT, WBHP máximo, tempo/fração aproximados a partir dos report steps, duração, timestamps, exit code e hashes de outputs/logs.
