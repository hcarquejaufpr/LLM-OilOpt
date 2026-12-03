# Validação do teste reservado

Congelamento prévio: `congelamento_calibracao.json` (SHA-256 3fa1ace47a210b8c8bcd1a8684e9d23a47ed2451bfa38cd8d1a9aa5aaef1ca74). C037–C044 foram avaliados somente depois da escolha por LOO, sem ajuste de coeficientes ou knots.

|Modelo|MAE|RMSE|MAPE %|R²|máx. abs.|
|---|---:|---:|---:|---:|---:|
|linear|343.00|360.44|0.0684|0.9166|505.22|
|quadratico_aditivo|164.96|216.64|0.0329|0.9699|443.84|
|pwl79|171.37|193.48|0.0341|0.9760|353.86|
|quadratico_interacoes|92.72|145.07|0.0185|0.9865|332.63|
|pwl79_100_interacoes|99.26|143.11|0.0198|0.9869|318.89|

Escolhido na calibração: **pwl79**, RMSE reservado 193.48 m³; melhor RMSE reservado observado: pwl79_100_interacoes (143.11 m³). A segunda classificação é apenas diagnóstico; não altera o modelo congelado.

A PWL com segundo knot e interações teve RMSE LOO 412,87 m³, embora seu RMSE reservado seja 143,11 m³. A diferença treino–LOO e a sensibilidade dos coeficientes indicam fragilidade/possível overfitting no suporte de treino; o teste reservado não autoriza promovê-la retrospectivamente. A quadrática com interações tem RMSE de ajuste baixo (54,22 m³) e LOO 219,60 m³, também mostrando custo de complexidade.

Erros por caso e por modelo estão em `previsoes_teste_reservado.csv`. R² reservado usa a variação dos oito FOPT reservados, que pode ser pequena; interpretar junto com MAE/RMSE e amplitude física.
