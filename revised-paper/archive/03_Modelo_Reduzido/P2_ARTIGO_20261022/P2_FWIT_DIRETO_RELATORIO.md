# P2 — avaliação controlada de FWIT direto

**Status:** desenvolvimento; nenhum congelamento realizado.

|Família|Parâmetros|RMSE LOO|RMSE E3|MAE E3|Máx. abs E3|Viés E3|
|---|---:|---:|---:|---:|---:|---:|
|total_linear|2|5636.85|26509.66|25052.72|37430.35|+25052.72|
|total_quadratic|3|5353.11|25663.51|24576.48|35244.12|+24576.48|
|linear_7d|8|5634.41|23015.05|21699.69|32707.01|+21699.69|
|linear_7d_plus_total2|9|3847.56|12230.48|11743.66|17010.69|+11743.66|
|quadratic_additive_7d|15|2320.77|8608.06|7580.11|14678.51|+7580.11|

## Seleção de desenvolvimento
- família: **quadratic_additive_7d**
- RMSE E3: **8608.06 m³**
- baseline direto antigo: **7782.23 m³**
- variação relativa de RMSE: **-10.6%**

## Regra
O E3 continua sendo validação de desenvolvimento. Nenhum coeficiente foi reajustado usando E3.
P2-E2 e C037-C044 permanecem fora do ajuste.

## Próximo passo
Revisar erros caso a caso e só então decidir a arquitetura híbrida antes do P2-E4.
