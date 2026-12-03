# Formulação MILP exata do problema P2 público

Fonte única dos dados: `shared/problema_p2_public.json` (schema `p2-public-problem-v3-semantic-closed`). O modelo maximiza a função surrogate FOPT para o parâmetro `epsilon_FWIT`. A extensão experimental de regimes presente no arquivo público está ativa.

## Variáveis e funções

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) é a realizada. (q_1=79{,}5); as demais (q_i) respeitam exatamente os intervalos publicados. Definem-se

\[
 Q=(\sum_i q_i-600)/20,\quad o_i=(q_i-80)/20,\quad
 Z=(\sum_i r_i-600)/20,\quad \rho_i=(r_i-80)/20.
\]

Cada déficit (d_i) é a expressão correspondente em `layer1_deficit_models`, usando os coeficientes públicos. Em particular, os termos `own2` de INJECT3 e `Q2` são as interpolações PWL públicas, e não potências quadráticas. Para INJECT2, INJECT4 e INJECT5, (d_i=0) e (r_i=q_i). Para os demais poços, (r_i=q_i-\operatorname{clip}(d_i,0,q_i)).

Os limites auxiliares publicados certificam (d_i^{\max}<q_i^{\min}) em todos os poços com déficit. Assim, no domínio original, \(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\). Esta identidade é uma consequência dos domínios, não uma restrição nova. Para (c_i=\max(d_i,0)), binária (b_i) e constantes válidas (L_i\le d_i\le U_i), o modelo usa

\[
 c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i b_i,\quad
 c_i\le d_i-L_i(1-b_i),\quad r_i=q_i-c_i.
\]

Os (L_i,U_i) são os valores de `deficit_bounds`, arredondados para fora em (10^{-8}) para acomodar os decimais publicados. Não são limites impostos à variável (d_i). `realized_bounds` também não é imposto como restrição.

Para cada tabela PWL pública, há uma binária (s_j) para cada intervalo entre nós adjacentes e uma fração contínua (t_j):

\[
 \sum_j s_j=1,\quad 0\le t_j\le s_j,\quad
 x=\sum_j [x_j s_j+(x_{j+1}-x_j)t_j],\quad
 f=\sum_j [f_j s_j+(f_{j+1}-f_j)t_j].
\]

Essa disjunção representa exatamente o gráfico da interpolação linear, inclusive nós compartilhados. É usada para `own2_INJECT3`, `Q2` e `Z2`; não há extrapolação. Os domínios das tabelas cobrem os argumentos do conjunto viável publicado. `Z2` entra em FOPT como interpolação PWL de (Z).

## Objetivo e restrições públicas

\[
 \max\; FOPT=\beta_0+\sum_{i=1}^8\beta_i\rho_i+\beta_{Z2}\,PWL_{Z2}(Z),
 \qquad FWIT=\gamma_0+\gamma_Z Z\le\epsilon_{FWIT}.
\]

Os coeficientes são lidos diretamente de `layer2`. O MILP implementa a cota FWIT por (Z\le(\epsilon_{FWIT}-\gamma_0)/\gamma_Z), pois \(\gamma_Z>0\). Também impõe \(\sum_iq_i\le636\).

Na extensão experimental, para (i\in\{6,7,8\}), (y_i\in\{0,1\}) obedece a

\[
 q_i\le90+(q_i^{\max}-90)y_i,\qquad
 q_i\ge q_i^{\min}+(90-q_i^{\min})y_i,
 \qquad\sum_{i=6}^8 y_i\le2,\qquad\sum_{i=6}^8q_i\le300.
\]

Em (q_i=90), ambos os valores de (y_i) são admissíveis, como exige a semântica pública. Os intervalos originais permanecem ativos. WBHP é apenas validação física externa e não participa do MILP. Gap zero certifica o ótimo do MILP formulado, não um ótimo físico do reservatório.

## Execução e verificação

`python3 solve.py --epsilon VALUE --output FILE` resolve com SciPy/HiGHS e grava JSON. `requested`, `realized`, `R`, `FOPT` e `FWIT` são recalculados diretamente das funções públicas após a solução. `verification` informa resíduos. Em caso de inviabilidade ou erro, o arquivo ainda registra o status e os campos de saída exigidos com valor nulo. Os resultados da execução local estão em `evidence.json`.
