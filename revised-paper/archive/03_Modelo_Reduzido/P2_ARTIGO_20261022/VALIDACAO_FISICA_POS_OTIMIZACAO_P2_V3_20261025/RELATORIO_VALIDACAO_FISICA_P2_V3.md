# Validação física pós-otimização — benchmark P2 v3

## Estado

**VALIDAÇÃO FÍSICA COMPLETA P1–P5.** As cinco políticas congeladas do benchmark P2 v3 foram executadas no OPM Flow. O vetor histórico divergente de P4 foi preservado apenas como evidência de proveniência e não foi utilizado como substituto da política P4 v3.

## Metodologia

- fonte dos vetores e previsões: `05_Experimentos_LLM/P2_V3_20261023/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json` (SHA-256 registrado em `AMBIENTE_E_FONTES.json`);
- Egg Model: deck `METRIC`, 60×60×7, oito injetores, quatro produtores, 3.600 dias em 120 períodos de 30 dias;
- OPM Flow 2026.04, MPI=1, OMP=1; comandos, ambiente, stdout/stderr, inputs, outputs e hashes preservados por política;
- `q_i`: setpoints solicitados; `r_i` OPM: média temporal ponderada de `WWIR` nos 3.600 dias; FOPT/FWIT: último valor acumulado;
- erros: OPM − surrogate/MILP; métricas agregadas calculadas sobre as cinco políticas P1–P5 (`n=5`), sem imputação ou substituição por resultados históricos.

## Previsto × OPM

| Política | Estado | q solicitado (INJECT1…8, Sm³/d) | FOPT previsto | FOPT OPM | erro FOPT | FWIT previsto | FWIT OPM | erro FWIT |
|---|---|---|---:|---:|---:|---:|---:|---:|
| P1 | COMPLETED | `[79.500000, 34.500000, 59.500000, 34.500000, 34.500000, 59.500000, 59.500000, 60.092164]` | 478838.354 | 489812.719 | 10974.365 | 1512109.412 | 1517727.500 | 5618.088 |
| P2 | COMPLETED | `[79.500000, 34.500000, 59.500000, 34.500000, 34.500000, 59.500000, 70.984404, 112.500000]` | 491681.539 | 497618.406 | 5936.867 | 1728051.611 | 1744080.500 | 16028.889 |
| P3 | COMPLETED | `[79.500000, 34.500000, 59.500000, 34.500000, 34.500000, 59.500000, 135.128436, 112.500000]` | 501313.864 | 503114.438 | 1800.573 | 1943993.811 | 1946268.500 | 2274.689 |
| P4 | COMPLETED | `[79.500000, 34.500000, 59.500000, 34.500000, 34.500000, 115.587180, 147.000000, 112.500000]` | 509075.025 | 509042.469 | -32.556 | 2159936.010 | 2146531.250 | -13404.760 |
| P5 | COMPLETED | `[79.500000, 34.500000, 128.586939, 34.500000, 34.500000, 64.913061, 147.000000, 112.500000]` | 511016.726 | 509861.906 | -1154.820 | 2236508.459 | 2209346.250 | -27162.209 |

## Vazões solicitadas, previstas e realizadas

| Política | q solicitado | r previsto | r OPM médio | ΔR total OPM−previsto (Sm³/d) |
|---|---|---|---|---:|
| P1 | `[79.500000, 34.500000, 59.500000, 34.500000, 34.500000, 59.500000, 59.500000, 60.092164]` | `[79.500000, 34.500000, 57.907836, 34.500000, 34.500000, 59.500000, 59.500000, 60.092164]` | `[79.500000, 34.500000, 59.500000, 34.500000, 34.500000, 59.500000, 59.500000, 60.092163]` | 1.592 |
| P2 | `[79.500000, 34.500000, 59.500000, 34.500000, 34.500000, 59.500000, 70.984404, 112.500000]` | `[79.500000, 34.500000, 58.847857, 34.500000, 34.500000, 59.500000, 70.910115, 107.742028]` | `[79.500000, 34.500000, 59.500000, 34.500000, 34.500000, 59.500000, 70.984406, 111.499192]` | 4.484 |
| P3 | `[79.500000, 34.500000, 59.500000, 34.500000, 34.500000, 59.500000, 135.128436, 112.500000]` | `[79.500000, 34.500000, 59.389402, 34.500000, 34.500000, 59.500000, 130.850650, 107.259948]` | `[79.500000, 34.500000, 59.500000, 34.500000, 34.500000, 59.500000, 131.256736, 107.476985]` | 0.734 |
| P4 | `[79.500000, 34.500000, 59.500000, 34.500000, 34.500000, 115.587180, 147.000000, 112.500000]` | `[77.804949, 34.500000, 59.500000, 34.500000, 34.500000, 110.466063, 141.979790, 106.749198]` | `[79.071809, 34.500000, 59.500000, 34.500000, 34.500000, 112.066021, 136.565789, 105.767626]` | -3.529 |
| P5 | `[79.500000, 34.500000, 128.586939, 34.500000, 34.500000, 64.913061, 147.000000, 112.500000]` | `[77.256680, 34.500000, 127.003803, 34.500000, 34.500000, 64.913061, 141.991459, 106.610815]` | `[77.555460, 34.500000, 126.880784, 34.500000, 34.500000, 64.913063, 135.896617, 105.174995]` | -7.355 |

Detalhes por poço, incluindo `WWIR_final` e WBHP máximo, estão em `TABELA_VAZOES.csv`.

## Métricas de erro — P1–P5 (n=5)

| Métrica | MAE | RMSE | Viés | Máximo absoluto |
|---|---:|---:|---:|---:|
| FOPT (Sm³) | 3979.836 | 5661.445 | 3504.886 | 10974.365 |
| FWIT (Sm³) | 12897.727 | 15563.647 | -3329.061 | 27162.209 |
| R total OPM−previsto (Sm³/d) | 3.539 | 4.236 | -0.815 | 7.355 |
| r por poço OPM−previsto (Sm³/d; n=40) | 0.601 | 1.509 | -0.102 | 6.095 |
| entrega OPM−q solicitado (Sm³/d; n=40) | 1.327 | 3.129 | -1.327 | 11.103 |

## Ranking, trade-off e P4

- o ranking físico completo de FOPT e FWIT foi preservado: **P1 < P2 < P3 < P4 < P5**;
- P1–P5 permanecem não dominadas entre si: maior FOPT acompanha maior FWIT;
- o trecho P3→P4→P5 preservou a ordenação prevista tanto para FOPT quanto para FWIT;
- as razões marginais OPM FOPT/FWIT não são estritamente decrescentes em todos os passos, mas caem de `0,029601` em P3→P4 para `0,013045` em P4→P5;
- o vetor histórico de P4 (`q3=81,850634…`, `q6=90,511356…`) foi mantido apenas para rastreabilidade. A validação final utilizou exclusivamente o vetor congelado P4 v3 (`q3=59,5`, `q6=115,587180…`).

## Limite de interpretação

O `gap=0` certifica o ótimo matemático global do MILP formulado. A comparação com o OPM mede erro do surrogate/MILP e consistência física observada das cinco políticas no Egg Model; não demonstra ótimo físico global do reservatório e não transforma erro de aproximação em ganho físico.

## Conclusão

As cinco políticas P1–P5 do benchmark P2 v3 foram executadas no OPM Flow e preservaram a ordenação e o trade-off previstos entre produção acumulada de óleo e injeção acumulada de água. Os erros entre surrogate/MILP e OPM Flow estão quantificados acima e representam discrepâncias de aproximação do modelo reduzido, não ganhos físicos. A validação física pós-otimização das cinco políticas P2 v3 é considerada concluída para o conjunto discreto e o domínio avaliados.
