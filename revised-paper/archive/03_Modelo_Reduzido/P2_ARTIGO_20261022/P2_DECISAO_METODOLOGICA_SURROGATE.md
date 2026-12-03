# P2 — Decisão metodológica para construção do surrogate

**Status:** decisão de desenvolvimento antes do E4.  
**Base:** leitura integral dos quatro artigos armazenados em `02_Artigos/PDFs/` e textos extraídos em `02_Artigos/Texto_Surrogates/`.

## 1. Princípio

O surrogate do P2 não será construído por tentativa sucessiva de equações até reduzir RMSE.

Será usado um **benchmark pré-definido de famílias de surrogate reconhecidas na literatura**, com:
- mesmo conjunto de calibração;
- mesmos dados de desenvolvimento;
- hiperparâmetros ajustados somente na calibração;
- E3 usado apenas como desenvolvimento;
- conjunto reservado mantido fechado até congelamento.

O RMSE é métrica de avaliação, não gerador de hipóteses.

## 2. Evidência dos artigos

### Babaei & Pan (2016)
**Performance comparison of several response surface surrogate models and ensemble methods for water injection optimization under uncertainty**  
Computers & Geosciences 91, 19–32. DOI 10.1016/j.cageo.2016.02.022.

Pontos relevantes:
- problema diretamente ligado a otimização de injeção de água;
- compara RBF cúbica, Kriging, MARS e combinações;
- usa Latin Hypercube Sampling como desenho inicial;
- mantém a mesma estratégia de otimização/amostragem para comparar os surrogates de forma justa;
- no estudo, RBF cúbica foi mais robusta que Kriging e MARS na maior parte dos casos;
- os autores relatam que uma resposta polinomial teve desempenho preliminar ruim e não foi levada ao benchmark principal;
- no Egg Model tridimensional foram usados 8 ou 16 controles, dependendo do número de períodos, com LHS inicial e posterior amostragem adaptativa;
- a escolha do surrogate é tratada como dependente do problema, não como universal.

**Uso no P2:** referência principal para comparar RBF e Kriging e para justificar um desenho experimental comum às famílias.

### Chen et al. (2019/2020)
**Global and Local Surrogate-Model-Assisted Differential Evolution for Waterflooding Production Optimization**  
SPE Journal, DOI 10.2118/199357-PA.

Pontos relevantes:
- aplicação direta em waterflood production optimization;
- inclui o Egg Model;
- usa RBF como surrogate;
- afirma explicitamente que a escolha do surrogate é dependente do problema;
- justifica RBF por sua menor sensibilidade ao aumento de dimensionalidade;
- usa LHS para a base inicial de amostras;
- em vez de depender de um surrogate global perfeito, adiciona amostras em regiões promissoras durante a otimização;
- separa busca global e refinamento local.

**Uso no P2:** referência central para Egg Model e para uma eventual etapa posterior de surrogate-assisted/adaptive sampling.

### Yu & Jafarpour (2022)
**Active Learning for Well Control Optimization with Surrogate Models**  
SPE Journal, DOI 10.2118/209191-PA.

Pontos relevantes:
- distingue surrogate global de surrogate local;
- mostra que um surrogate offline pode falhar quando a otimização se desloca para fora da região bem representada pelo treinamento;
- propõe active learning: novas simulações são adicionadas ao longo da trajetória de otimização;
- enfatiza que o surrogate precisa ser suficientemente preciso na região relevante para a decisão, e não necessariamente em todo o espaço;
- compara treinamento offline e treinamento adaptativo.

**Uso no P2:** se o benchmark estático não fornecer precisão suficiente, a próxima melhoria será amostragem ativa/local, e não tentativa arbitrária de novas equações.

### Wang et al. (2023)
**A critical review on intelligent optimization algorithms and surrogate models for conventional and unconventional reservoir production optimization**  
Fuel 350, 128826. DOI 10.1016/j.fuel.2023.128826.

Pontos relevantes:
- revisão confirma o uso de RBF, Gaussian Process/Kriging, RSM, SVR, redes neurais, PCE e outros em produção de reservatórios;
- destaca que não existe uma regra teórica universal para escolha do surrogate;
- chama atenção para dimensionalidade, hiperparâmetros e model-management strategy;
- cita active learning, infill sampling e outras estratégias de gerenciamento como caminhos para melhorar precisão/eficiência;
- ressalta que surrogate-assisted optimization reduz custo computacional com algum compromisso de precisão.

**Uso no P2:** referência de enquadramento metodológico e justificativa da comparação controlada.

## 3. Arquitetura metodológica adotada

### Etapa A — benchmark estático
Comparar, com os mesmos dados:

1. **RSM quadrática**  
   Papel: baseline simples e interpretável, com boa compatibilidade posterior com PWL/MILP.

2. **RBF**  
   Papel: candidato principal apoiado por Babaei & Pan e Chen et al.

3. **Kriging / Gaussian Process**  
   Papel: comparador clássico e capaz de representar não linearidades; útil também para avaliar incerteza.

A comparação considera:
- LOO/CV somente na calibração;
- RMSE, MAE, viés e erro máximo;
- desempenho em E3 como desenvolvimento;
- estabilidade;
- complexidade;
- compatibilidade com a etapa posterior PWL/SOS2/MILP.

### Etapa B — decisão
A escolha não será feita automaticamente pelo menor RMSE.

Critério:
1. precisão adequada;
2. ausência de comportamento anômalo/extrapolação;
3. estabilidade;
4. justificativa física/metodológica;
5. viabilidade de integração ao problema de otimização.

### Etapa C — somente se necessário
Se nenhum surrogate estático for suficientemente confiável, adotar **active/infill sampling** inspirado por Chen et al. e Yu & Jafarpour:
- identificar região promissora;
- executar novas simulações OPM nessa região;
- atualizar o surrogate;
- repetir sob orçamento pré-definido.

Isso substitui a abordagem de acrescentar termos arbitrários à regressão.

## 4. Relação com o MILP/PWL

RBF ou Kriging não precisam necessariamente ser inseridos diretamente no MILP.

Fluxo metodológico possível:

```
OPM Flow
   ↓
DOE / amostragem
   ↓
surrogate de referência (RSM / RBF / Kriging)
   ↓
seleção metodológica
   ↓
aproximação PWL/SOS2 da resposta selecionada
   ↓
MILP
   ↓
solução ótima
   ↓
validação física no OPM Flow
```

Assim, o melhor surrogate pode servir como **representação de referência** da resposta física, enquanto PWL/SOS2 fornece a representação tratável pelo MILP.

## 5. Decisão para o P2

Neste momento:
- manter RSM, RBF e Kriging no benchmark;
- tratar RBF como **candidato principal**, não como vencedor pré-definido;
- não criar novas famílias por tentativa e erro;
- não abrir E4;
- não rodar otimização P2 ainda;
- após o benchmark, decidir se os 39 casos são suficientes ou se é necessário um DOE/amostragem adicional metodologicamente planejado;
- caso seja necessário adicionar simulações, usar estratégia de LHS/infill/active sampling, com critério definido antes de rodar o OPM.

## 6. Referências

- Babaei, M.; Pan, I. (2016). *Performance comparison of several response surface surrogate models and ensemble methods for water injection optimization under uncertainty*. Computers & Geosciences, 91, 19–32. DOI: 10.1016/j.cageo.2016.02.022.
- Chen, G.; Zhang, K.; Zhang, L.; Xue, X.; Ji, D.; Yao, C.; Yao, J.; Yang, Y. (2020). *Global and Local Surrogate-Model-Assisted Differential Evolution for Waterflooding Production Optimization*. SPE Journal, 25, 105–118. DOI: 10.2118/199357-PA.
- Yu, J.; Jafarpour, B. (2022). *Active Learning for Well Control Optimization with Surrogate Models*. SPE Journal. DOI: 10.2118/209191-PA.
- Wang, L.; Yao, Y.; Luo, X.; et al. (2023). *A critical review on intelligent optimization algorithms and surrogate models for conventional and unconventional reservoir production optimization*. Fuel, 350, 128826. DOI: 10.1016/j.fuel.2023.128826.
