# Análise técnica da Etapa 2

Integridade: **OK**; 35/35 casos, horizonte 3600 dias, 120 report steps por caso salvo observações na tabela. Saídas e entradas conferidas por SHA-256 contra recibos por caso; exit code, estado e marcador de término nos logs conferidos. Erros: nenhum.

## Desenho e calibração

Treino: 13 casos da Etapa 1 mais 27 da Etapa 2 (C014–C036 e A1–A4). Os oito C037–C044 foram excluídos de ajuste, escolha de família e knots. A comparação e os coeficientes foram gravados em `congelamento_calibracao.json` antes da avaliação reservada. Os knots 79,5 e 100 foram candidatos pré-especificados; nenhuma posição foi otimizada. Escala: z=(q−70)/20.

|Modelo|p|rank|cond.|RMSE treino|RMSE LOO|MAE LOO|R² LOO|folds|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|linear|5|5|2.08|403.95|533.42|406.86|0.9408|40/40|
|quadratico_aditivo|9|9|9.28|103.99|176.84|129.18|0.9935|40/40|
|pwl79|9|9|8.91|118.26|165.51|137.31|0.9943|40/40|
|quadratico_interacoes|15|15|17.17|54.22|219.60|137.88|0.9900|40/40|
|pwl79_100_interacoes|19|19|29.74|75.41|412.87|264.96|0.9645|40/40|

**Melhor por RMSE LOO:** pwl79. Mudança relativa máxima da norma dos coeficientes não constantes entre folds: 0.048. Valores absolutos de FOPT próximos a 500 mil m³ tornam MAPE pequeno mesmo quando diferenças entre políticas são menores que os erros.

Modelos com interações têm mais parâmetros e maior risco de instabilidade em vértices. PWL com hinges não prova que 79,5 ou 100 sejam limiares físicos. Condição reportada usa bases explicitadas no congelamento; a extrapolação fora da cobertura conjunta não é certificada por limites marginais.

## Física

78/280 pares caso-poço tiveram derating em ao menos um report step; 82/280 atingiram 419,9 bar; déficit acumulado aproximado por integração de WWIR = 464,228.5 m³. Frequências e déficits individuais constam em `REQUESTED_VS_REALIZED.csv`. A aproximação de tempo usa o endpoint direito de intervalos de 30 dias.

|Poço|Casos com derating|Maior déficit médio %|
|---|---:|---:|
|INJECT1|34|2.82|
|INJECT2|0|-0.00|
|INJECT3|2|1.35|
|INJECT4|0|-0.00|
|INJECT5|0|-0.00|
|INJECT6|15|4.68|
|INJECT7|5|5.21|
|INJECT8|22|6.97|

A vazão solicitada representa a política de controle sob limite de pressão, enquanto a vazão realizada é uma resposta endógena. Logo, requested continua informativa para predizer a política sob este deck; não se deve interpretar seu coeficiente como efeito da vazão física efetivamente injetada.

## Extremos e adaptativos

|ID|soma requested|soma média realizada|FOPT|FWIT|FWPT|poços com derating|
|---|---:|---:|---:|---:|---:|---|
|C029|636.00|627.69|501617.84|2259293.50|1757629.00|INJECT1,INJECT7|
|C036|636.00|632.28|502417.25|2276072.25|1773608.38|INJECT1,INJECT3|
|A1|632.50|629.71|502538.38|2266851.50|1764266.75|INJECT1,INJECT3,INJECT8|
|A2|618.00|614.98|501210.97|2213855.25|1712599.88|INJECT1,INJECT6,INJECT8|
|A3|632.50|627.53|502010.50|2258836.50|1756779.25|INJECT1,INJECT6,INJECT7|
|A4|618.00|614.43|501159.41|2211866.50|1710663.00|INJECT1,INJECT8|

## Comparação com Etapa 1

O desenho conjunto passou a identificar interações par-a-par (15/15 parâmetros na quadrática com interações) e dá suporte adicional aos ramos altos. As quatro exclusões LOO problemáticas da PWL simples na Etapa 1 tornaram-se estimáveis: 40/40 folds, posto 9/9. A Etapa 1 favorecia a quadrática aditiva no ajuste local; a base ampliada favorece PWL79,5 por RMSE LOO (165,51 versus 176,84 m³). O modelo com segundo knot 100 e interações também tem posto pleno e 40/40 folds, mas RMSE LOO 412,87 m³ e mudança relativa máxima dos coeficientes não constantes de 0,327; portanto, o segundo knot não ganhou suporte preditivo suficiente para promoção. Interações são identificáveis, porém os candidatos com interações tiveram CV pior que a PWL simples. A suficiência global das quatro variáveis permanece condicional ao deck e aos quatro injetores fixos.

O contraste a total nominal constante entre C029 e C036 (636 m³/d) produziu FOPT de 501.617,84 e 502.417,25 m³: alocação importa além do total. Em C027, q8 solicitado 112,5 m³/d realizou em média 107,18; em C029, q7 139,5 realizou 132,23; em C031, q6 118,35 realizou 114,66. Há regiões em que aumentar nominalmente um controle rende incremento físico menor que o solicitado. FOPT, FWIT e FWPT dos extremos e adaptativos estão na tabela acima; a soma das vazões médias temporais ×3600 difere de FWIT nativo em apenas 21,85–383,92 m³ nos 35 casos, por discretização/relato, e FWIT nativo permanece a referência de acumulado.

WBHP limita a realização e exige cautela no uso do surrogate PWL/MILP. Os coeficientes dos modelos usam *requested* como controle operacional e incluem implicitamente o mecanismo de pressão do simulador; alterar a política de WBHP, o deck ou os quatro controles fixos exige nova avaliação. Nenhuma restrição de WBHP foi adicionada ao MILP.
