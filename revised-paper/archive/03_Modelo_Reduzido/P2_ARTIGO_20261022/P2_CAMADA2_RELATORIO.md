# P2 Camada 2 — realized_mean → FOPT/FWIT

**Status:** desenvolvimento; E2 não usado no ajuste. E3 é validação de desenvolvimento sem refit da Camada 1.

|Resposta|Família|RMSE LOO calib.|RMSE E3 oracle|RMSE E3 end-to-end|RMSE surrogate direto antigo E3|
|---|---|---:|---:|---:|---:|
|FOPT|linear_8d_plus_total2|276.192|430.215|211.501|692.382|
|FWIT|total_real_linear|58.867|205.295|12234.978|7782.235|

## Leitura
- **Oracle:** usa realized_mean observado no OPM para testar se a representação física resolve o erro.
- **End-to-end:** usa realized_mean previsto pela Camada 1; é a métrica relevante para o futuro otimizador.
- **Baseline direto:** surrogate quadrático anterior usando somente requested.

## Próximo passo
Se o fluxo end-to-end melhorar materialmente o baseline direto, congelar a arquitetura em duas camadas e desenhar P2-E4 reservado.
