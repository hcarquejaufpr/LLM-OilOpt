# P2 — Referências metodológicas para surrogate modeling

## Objetivo
Substituir a seleção ad hoc de equações por um benchmark metodológico de famílias de surrogate estabelecidas na literatura de otimização de reservatórios.

## Referências principais

1. Babaei, M.; Pan, I. (2016). *Performance comparison of several response surface surrogate models and ensemble methods for water injection optimization under uncertainty*. Computational Geosciences, 91, 19–32.
   - Contexto: waterflood e otimização de vazões de injeção.
   - Técnicas: response surfaces, Kriging, MARS, RBF e ensembles.
   - Resultado relevante: RBF cúbica mostrou desempenho robusto e frequentemente superior às alternativas avaliadas.
   - Uso no P2: referência central para o benchmark RSM vs RBF vs Kriging.

2. Chen, G.; Zhang, K.; Zhang, L.; Xue, X.; Ji, D.; Yao, C.; Yao, J.; Yang, Y. (2020). *Global and Local Surrogate-Model-Assisted Differential Evolution for Waterflooding Production Optimization*. SPE Journal, 25, 105–118.
   - Contexto: waterflood production optimization.
   - Inclui aplicação no Egg Model.
   - Uso no P2: referência direta para surrogate-assisted optimization no mesmo benchmark físico.

3. Yu, J.; Jafarpour, B. (2022). *Active Learning for Well Control Optimization with Surrogate Models*. SPE Journal.
   - Contexto: otimização de controles de poço em waterflood.
   - Técnica: active learning para melhorar localmente o surrogate nas regiões relevantes à otimização.
   - Uso no P2: possível etapa posterior caso um surrogate global não seja suficiente.

4. Wang, L.; Yao, Y.-D.; Luo, X.; Zhao, G.-X.; Lai, F.-P. (2023). *A critical review on intelligent optimization algorithms and surrogate models for conventional and unconventional reservoir production optimization*. Fuel.
   - Uso no P2: referência de revisão para enquadramento metodológico do uso de surrogates em otimização de produção.

## Decisão metodológica atual
Benchmark controlado:
- RSM polinomial;
- RBF;
- Kriging / Gaussian Process.

Mesmo conjunto de calibração: 39 casos.
Mesmo conjunto de desenvolvimento: P2-E3, 12 casos.
P2-E2 e conjuntos reservados permanecem fora do ajuste.

## Critérios de decisão
A técnica não será escolhida apenas pelo menor RMSE.

Serão considerados:
1. erro em E3;
2. estabilidade em validação cruzada na calibração;
3. viés e erro máximo;
4. complexidade;
5. interpretabilidade;
6. possibilidade de aproximação ou reformulação para PWL/SOS2/MILP.

E3 continua sendo desenvolvimento. A arquitetura final só poderá ser avaliada de forma independente após congelamento e abertura do conjunto reservado apropriado.
