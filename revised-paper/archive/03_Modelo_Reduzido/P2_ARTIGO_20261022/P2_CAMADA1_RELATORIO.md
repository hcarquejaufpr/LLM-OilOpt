# P2 Camada 1 — requested → realized_mean

**Status:** desenvolvimento; famílias escolhidas e reajustadas em 51 casos, ainda não validadas em P2-E4.

E2 não foi usado no ajuste. E3 foi usado como validação de desenvolvimento.

|Poço|Família selecionada|RMSE LOO calib.|RMSE E3|RMSE refit 51|
|---|---|---:|---:|---:|
|INJECT1|total_linear|0.4631|0.8545|0.5164|
|INJECT2|zero|0.0000|0.0000|0.0000|
|INJECT3|own_total_quadratic|0.0580|0.3721|0.1548|
|INJECT4|zero|0.0000|0.0000|0.0000|
|INJECT5|zero|0.0000|0.0000|0.0000|
|INJECT6|own_total_linear|0.5759|1.9222|0.7730|
|INJECT7|own_total_linear|0.9531|0.5727|0.5837|
|INJECT8|own_total_linear|0.6738|0.4616|0.5369|

## Erro agregado da vazão total realizada no E3
- MAE: 2.6055 Sm³/d
- RMSE: 2.9273 Sm³/d
- máximo absoluto: 4.4778 Sm³/d
- viés: +2.6055 Sm³/d

## Modelo direto de Qtotal_realized
- família selecionada: requested_linear_plus_total2
- RMSE E3: 3.4317 Sm³/d
- RMSE refit 51: 0.7201 Sm³/d

## Interpretação
A Camada 1 converte setpoints solicitados em vazões médias realizadas antes de FOPT/FWIT.
INJECT2/4/5 podem permanecer identidade se o erro observado continuar nulo.
Os demais poços usam a família mais simples compatível com o desempenho no E3.

## Próximo passo
Construir Camada 2: realized_mean → FOPT/FWIT. Só depois congelar a arquitetura completa e criar P2-E4 reservado.
