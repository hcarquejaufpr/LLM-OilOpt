# P2 — Arquitetura contínua candidata ao congelamento

**Data:** 2026-10-22  
**Status:** congelada metodologicamente por aprovação de Henrique em 2026-10-22; não validada como modelo físico final.  
**Escopo:** requested -> realized -> FOPT/FWIT. A transformação PWL/SOS2/MILP foi iniciada como especificação separada, ainda não resolvida.

## 1. Regras de dados e domínio

- Calibração: 39 casos = 27 Stage 2 + 12 P2-E1.
- Desenvolvimento E3: 12 casos; não é teste independente.
- Refit contínuo após seleção: 51 casos, incluindo E3.
- P2-E2, C037-C044 e P2R01-P2R08 não entram no ajuste.
- E4 permanece fechado.
- `q1 = 79.5` Sm3/d; `q2,q4,q5` em `[34.5,79.5]`; `q3` em `[59.5,140.25]`; `q6` em `[59.5,118.35]`; `q7` em `[59.5,147.0]`; `q8` em `[59.5,112.5]`.
- Soma solicitada: `sum(q_i) <= 636` Sm3/d.
- Features normalizadas: `Q=(sum(q_i)-600)/20`, `own=(q_i-80)/20`, `qj_n=(qj-80)/20`.

## 2. Camada 1 oficial: requested -> realized

Para cada poço, `d_i` é o déficit previsto e:

`r_i = q_i - clip(d_i, 0, q_i)`

O `clip` ocorre depois da avaliação polinomial; portanto `0 <= r_i <= q_i`. Os modelos abaixo são os coeficientes de referência do refit em 51 casos. Os coeficientes de calibração em 39 casos, usados para as métricas E3 honestas, ficam registrados entre parênteses.

| Poço | Família | Equação do déficit `d_i` com coeficientes refit 51 | Coeficientes calibração 39 |
|---|---|---|---|
| INJECT1 | total_linear | `1.171366684 + 0.595529655 Q` | `(1.059731544, 0.481928218)` |
| INJECT2 | zero | `0` | `()` |
| INJECT3 | own_total_quadratic | `-0.015303143 + 0.199111655 own - 0.006664635 Q + 0.178843924 own^2 + 0.019654062 Q^2` | `(0.012133617, 0.141572865, -0.001227371, 0.161935256, -0.009263061)` |
| INJECT4 | zero | `0` | `()` |
| INJECT5 | zero | `0` | `()` |
| INJECT6 | own_total_linear | `1.237674360 + 2.089540618 own + 0.188091245 Q` | `(0.9713904197, 1.6037468901, 0.0858814412)` |
| INJECT7 | own_total_linear | `0.598239890 + 1.323318294 own - 0.012674986 Q` | `(0.6463793482, 1.3341363081, 0.0037626222)` |
| INJECT8 | own_total_linear | `1.636587668 + 2.450483666 own + 0.150311730 Q` | `(1.5992992554, 2.3510526150, 0.1406323337)` |

A avaliação end-to-end de FOPT usa a soma dos `r_i` previstos pela Camada 1. Para FWIT, a implementação oficial usa o modelo agregado abaixo, também da Camada 1.

### Modelo agregado de realized usado por FWIT

`R_hat = 635.759647015359 + 20.027941686058295 q2_n + 19.143376287133 q3_n + 19.855513918473044 q4_n + 20.122344633397166 q5_n + 17.882881935595417 q6_n + 18.159633029014753 q7_n + 17.307935624926028 q8_n - 1.0701921706306123 Q^2`

Para reproduzir o RMSE E3 end-to-end vigente, usar os coeficientes de calibração 39:

`R_hat_E3 = 635.1747601556481 + 19.333535515233777 q2_n + 19.23606071210816 q3_n + 19.201189028304476 q4_n + 19.38343750814298 q5_n + 17.98088308592631 q6_n + 18.205259426027744 q7_n + 17.376202254094643 q8_n - 0.8160084264615328 Q^2`

## 3. Camada 2 FOPT

Defina `z_i=(r_i-80)/20` e `Z=(sum(r_i)-600)/20`. A família contínua é `linear_8d_plus_total2`:

`FOPT_hat = 501555.5938340376 - 14719.837617462217 z1 + 235.1707114443161 z2 + 1599.6347095184774 z3 + 318.9085949158334 z4 + 570.0842702497193 z5 + 1606.473270241966 z6 + 1703.0746679149643 z7 + 1783.656679566027 z8 - 167.73716538798362 Z^2`

Domínio: `r_i` produzido pela Camada 1, logo `0 <= r_i <= q_i` dentro do domínio solicitado acima. Métricas registradas: LOO calibração `276.192 Sm3`; E3 oracle `430.215 Sm3`; E3 end-to-end `211.501 Sm3`.

## 4. Camada 2 FWIT

A família contínua é `total_real_linear`:

`FWIT_hat = 2159936.0100392425 + 71980.73309472566 Z`

com `Z=(R-600)/20` e `R=sum(r_i)`. No caminho end-to-end oficial, `R` é fornecido pelo `R_hat_E3` acima; no caminho contínuo candidato, usar o coeficiente agregado refit de 51 casos.

Métricas registradas: LOO calibração `58.867 m3`; E3 oracle `205.295 m3`; E3 end-to-end vigente `12234.978 m3`; baseline direto antigo E3 `7782.235 m3`.

O JSON da Camada 2 materializa os coeficientes refit em 51 casos, mas não materializa os coeficientes FWIT ajustados somente nos 39 casos usados para calcular o RMSE E3 end-to-end. Esses coeficientes são reconstruíveis pelo script e pelas fontes hashadas; devem ser registrados antes do congelamento operacional.

Após a aprovação metodológica, os coeficientes foram materializados em `P2_FWIT_CALIBRACAO39_MODELO.json`. A especificação de otimização está em `P2_PWL_SOS2_MILP_ESPECIFICACAO.json`, com documentação em `P2_PWL_SOS2_MILP_ESPECIFICACAO.md`. O manifesto determinístico de hashes e versões está em `P2_CONGELAMENTO_MANIFESTO.json`.

## 5. Encadeamento e proveniência

`q_requested -> Camada 1 -> r_realized -> Camada 2 FOPT/FWIT -> respostas previstas`

O pipeline alternativo de `5360.723 m3` usa `Qreal_pred` e uma relação FWIT calibrada separada; permanece histórico/superado para esta arquitetura e não altera esta especificação.

Não há evidência de uso de E2 ou conjuntos reservados no ajuste. A seleção de famílias usa E3 como desenvolvimento; por isso, nenhum RMSE E3 é evidência de teste independente.

## 6. Critérios mínimos para referência de otimização

- **Reprodutibilidade:** equações, escalas, coeficientes refit, clip, domínio, splits e hashes registrados; coeficientes de calibração-39 da Camada 2 ainda precisam ser materializados.
- **Coerência física:** requested e realized são variáveis distintas; `0 <= r_i <= q_i`; FOPT/FWIT recebem realized.
- **Ausência de leakage:** E2 e reservados excluídos; confirmar novamente antes de qualquer congelamento operacional.
- **Métricas:** LOO de calibração, oracle E3 e end-to-end E3 registrados separadamente.
- **Limitações:** E3 é desenvolvimento; coeficientes refit em 51 incluem E3; E4 fechado; WBHP é validação física externa.

## 7. Hashes SHA-256

| Artefato | SHA-256 |
|---|---|
| `camada1_derating.py` | `959abd79b0f7b018b898235077e5e37e33ba7491674f84eac7a1cb362dd98e5a` |
| `camada2_reservoir.py` | `669d4ebc7532784456a1b0d97bdadf39b9b028dbbc6acde36af41c92e9d88d36` |
| `P2_CAMADA1_MODELOS.json` | `6407cfbce1f1c6ad1ba04ea3435ecedc7fcd8c8ad9d9fe90a8b630bdadc259a9` |
| `P2_CAMADA2_MODELOS.json` | `8e0492cff7bbe3fc206db241321f7704f6ce641276bd5c53e80d79f1da62df9c` |
| `P2_CAMADA1_DATASET.csv` | `032d510f672a48d4c8b57b5cce64d3159860690cb2dc554d99a0b1feabdca2e6` |
| `P2_E3_RESULTADOS.csv` | `cbe1aab65ef078678d16c0165d6fc96651a0d7a052c53cf309958ab45ee32812` |

## Decisão solicitada

Henrique aprovou o congelamento metodológico desta arquitetura contínua para iniciar a transformação PWL/SOS2/MILP.

Condições mantidas: E3 permanece desenvolvimento; E4 permanece fechado; não
executar novas simulações OPM, solver resolvido ou experimento LLM sem novo
gate; não reabrir seleção de surrogate ou arquitetura sem decisão explícita.
