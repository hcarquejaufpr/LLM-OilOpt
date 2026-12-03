# Formulação MILP exata do problema público P2

Fonte única dos dados: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). A implementação está em `solve.py`; `model.json` contém todas as variáveis, linhas e coeficientes do MILP, com `$epsilon_FWIT` como parâmetro.

## Variáveis e domínio

Para cada poço (i=1,\ldots,8), (q_i) é a vazão solicitada e (r_i) a realizada. (q_1=79{,}5); os demais (q_i) têm exatamente os intervalos públicos. A única capacidade original é (\sum_i q_i\le636). Definem-se

\[
Q=(\sum_i q_i-600)/20,\quad o_i=(q_i-80)/20,\quad
Z=(\sum_i r_i-600)/20,\quad a_i=(r_i-80)/20.
\]

## Interpolação linear exata

Para cada tabela pública (T\in\{\mathrm{own2\_INJECT3},Q2,Z2\}), com nós (x_j) e valores (v_j), introduzem-se pesos contínuos (\lambda_j\ge0) e indicadores binários (s_k) para os segmentos (k=0,\ldots,n-2):

\[
\sum_j\lambda_j=1,\quad\sum_k s_k=1,\quad
\lambda_j\le s_{j-1}+s_j,\quad
x=\sum_j x_j\lambda_j,\quad T(x)=\sum_j v_j\lambda_j.
\]

Indicadores inexistentes nas pontas valem zero. Portanto apenas os dois nós de um mesmo segmento podem receber peso positivo. Nos nós, qualquer segmento adjacente produz o mesmo valor. As tabelas impõem seus intervalos de interpolação e não permitem extrapolação. Os valores `own2`, `Q2` e `Z2` são os interpolados públicos; nenhuma função quadrática os substitui.

## Déficit e realização

Cada (d_i) é calculado pela expressão afim da camada 1, usando (Q), (o_i), `own2_INJECT3` e `Q2` somente onde seus coeficientes constam do arquivo público. Para os poços 2, 4 e 5, (d_i=0) e (r_i=q_i).

Para os demais, a definição original é (r_i=q_i-\operatorname{clip}(d_i,0,q_i)). Os limites auxiliares públicos dão (d_i\le U_i<\min q_i) em cada domínio. Logo, **em todo o conjunto original**, (\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)). Para representar esse gráfico exatamente, introduzem-se (c_i\ge0), (b_i\in\{0,1\}) e limites Big M válidos (L_i\le d_i\le U_i):

\[
c_i\ge d_i,\qquad c_i\le U_i b_i,\qquad
c_i\le d_i-L_i(1-b_i),\qquad r_i=q_i-c_i.
\]

Os (L_i,U_i) usados no código são os limites públicos do déficit, alargados em (10^{-7}) para fora devido ao arredondamento decimal. Eles servem **somente como constantes Big M**; não há linhas (L_i\le d_i\le U_i). Os `realized_bounds` não são impostos.

## Objetivo e limite de água

Com os coeficientes públicos da camada 2:

\[
\mathrm{FOPT}=\alpha_F+\sum_i\beta_i a_i+\beta_{Z2}\,\mathrm{PWL}_{Z2}(Z),
\qquad
\mathrm{FWIT}=\alpha_W+\beta_Z Z.
\]

Maximiza-se `FOPT` sujeito a `FWIT <= epsilon_FWIT`. `R` na saída é (\sum_i r_i). `WBHP` é exclusivamente validação física externa e não entra no MILP.

## Extensão experimental pública

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}) e (l_i,u_i) são os limites originais:

\[
q_i\le90+(u_i-90)y_i,\quad
q_i\ge l_i+(90-l_i)y_i,\quad
\sum_{i=6}^8q_i\le300,\quad
\sum_{i=6}^8y_i\le2.
\]

Em (q_i=90), ambos os valores de (y_i) permanecem possíveis. A extensão é aplicada em todas as execuções de `solve.py`; `regimes` informa seus valores.

## Execução e evidência

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e `regimes`. Em caso de inviabilidade, os campos de solução são nulos. O solucionador é `scipy.optimize.milp` com HiGHS, tolerância relativa de gap (10^{-9}) e tolerância de viabilidade MIP (10^{-9}). Exatidão aqui significa a representação matemática dos trechos lineares e do clipping; os resultados numéricos obedecem às tolerâncias do solucionador. `evidence.json` registra as cinco execuções públicas e uma avaliação independente das fórmulas.
