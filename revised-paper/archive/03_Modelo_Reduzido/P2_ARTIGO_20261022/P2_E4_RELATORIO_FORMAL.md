# P2 E4 — relatório formal

**Status:** PASS_WITH_BLOCKED_POLICY_LAYER

A comparação de política otimizada permanece BLOCKED por ausência de MILP resolvido e de execução OPM nova.

## Critérios congelados

| Critério | Status |
|---|---|
| domain_clip | PASS |
| extrapolation | PASS |
| R_coherence | PASS |
| capacity_requested | PASS |
| continuous_FOPT | PASS |
| continuous_FWIT | PASS |
| PWL_FOPT | PASS |
| PWL_FWIT | PASS |
| WBHP | PASS |

## Camada 1

| Escopo | Comparação | MAE | RMSE | Máx. abs. | Bias | Erro relativo máx. |
|---|---|---:|---:|---:|---:|---:|
| R | continuous_vs_opm | 1.776226 | 2.060548 | 3.502971 | -1.352581 | 0.00568500 |
| R | pwl_vs_continuous | 0.005641 | 0.007053 | 0.009240 | 0.005641 | 0.00001540 |

## Camada 2 e cadeia completa

| Resposta | Camada | MAE | RMSE | Máx. abs. | Bias | Erro relativo máx. |
|---|---|---:|---:|---:|---:|---:|
| FOPT | continuous_vs_opm | 378.590738 | 457.270448 | 859.566601 | 377.592642 | 0.00170457 |
| FOPT | pwl_vs_continuous | 8.682621 | 8.742191 | 10.034728 | 8.682621 | 0.00001974 |
| FWIT | continuous_vs_opm | 6409.839928 | 7459.299798 | 12862.757282 | -4911.793063 | 0.00579951 |
| FWIT | pwl_vs_continuous | 0.000000 | 0.000000 | 0.000000 | 0.000000 | 0.00000000 |

## Ordenação

- FOPT `continuous_vs_opm`: FAIL; discordantes=1, empates=0
- FOPT `pwl_vs_continuous`: PASS; discordantes=0, empates=0
- FWIT `continuous_vs_opm`: PASS; discordantes=0, empates=0
- FWIT `pwl_vs_continuous`: PASS; discordantes=0, empates=0

## Proveniência

- `PROTOCOLO_E4_P2_20261022.md`: `764399df661c240b837bfa4d3c4e7a8807ff43aa8271dc789e5c25b59ed60ad5`
- `MATRIZ_P2_E1_E2.csv`: `e868e2dc4f8d6a490f76dae542bf7d3ddd2e8b66ea00eadf5b84cf8dbbb108ed`
- `P2_CAMADA1_MODELOS.json`: `6407cfbce1f1c6ad1ba04ea3435ecedc7fcd8c8ad9d9fe90a8b630bdadc259a9`
- `P2_CAMADA2_MODELOS.json`: `8e0492cff7bbe3fc206db241321f7704f6ce641276bd5c53e80d79f1da62df9c`
- `P2_PWL_SOS2_MILP_ESPECIFICACAO.json`: `cdd2d066a202e69b7e9116da1ccb33ac51a74e00ee910d8e48e714558f881fe3`
- `P2_CONGELAMENTO_MANIFESTO.json`: `61217fa29903e169b37f8397c151fac539b88a715adcf2723017dd9fe6a1f653`
