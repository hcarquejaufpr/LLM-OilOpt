# Formulação MILP exata do problema público P2

Fonte única: `shared/problema_p2_public.json` (schema `p2-public-problem-v3-semantic-closed`). Esta formulação inclui a extensão experimental de regimes descrita no mesmo arquivo. `epsilon_FWIT` é parâmetro de entrada; maximiza-se FOPT.

## Variáveis e funções

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. Impõe-se (q_1=79.5), os domínios públicos de (q_2,…,q_8) e ∑_i q_i ≤ 636. Definem-se (Q=(\sum_i q_i-600)/20), (o_i=(q_i-80)/20), (R=\sum_i r_i), (Z=(R-600)/20), (v_i=(r_i-80)/20). Cada déficit (d_i) segue exatamente os coeficientes de `layer1_deficit_models`; termos ausentes são zero. Para INJECT3, os termos `own2` e `Q2` são os valores das interpolações lineares públicas, não quadrados analíticos.

A realização é (r_i=q_i-\operatorname{clip}(d_i,0,q_i)). Nos poços 2, 4 e 5, (d_i=0) e (r_i=q_i). Nos demais, os limites auxiliares públicos asseguram (d_i\le U_i<\min q_i). Portanto, em todo o conjunto admissível, (\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)). Esta identidade elimina somente o limite superior inativo do clipping; não altera sua função.

Para cada déficit não nulo, introduz-se (t_i=\max(0,d_i)) e binária (c_i). Com (L_i,U_i) iguais aos limites auxiliares públicos ligeiramente alargados em (10^{-7}) para arredondamento:

\[
 t_i\ge d_i,\quad t_i\ge0,\quad t_i\le U_i c_i,\quad
 t_i\le d_i-L_i(1-c_i),\quad r_i=q_i-t_i.
\]

Esses limites são usados apenas como constantes Big-M válidas; não há restrições independentes sobre déficits ou realizações. Como os limites cobrem todo o domínio original, a disjunção representa exatamente o gráfico do clipping nesse domínio.

## Interpolação linear exata

Para cada tabela pública `own2_INJECT3`, `Q2` e `Z2`, com nós (x_j) e valores (f_j), há uma binária (b_j) e uma fração contínua (a_j) por segmento consecutivo. Impõe-se

\[
 \sum_j b_j=1,\quad 0\le a_j\le b_j,\quad
 x=\sum_j[x_jb_j+(x_{j+1}-x_j)a_j],\quad
 f=\sum_j[f_jb_j+(f_{j+1}-f_j)a_j].
\]

Assim, exatamente um segmento fica ativo, inclusive nos nós compartilhados, e não há extrapolação. Os valores publicados da tabela são preservados literalmente; nenhuma interpolação é substituída por função quadrática.

## Objetivo, orçamento e extensão experimental

FOPT é a expressão afim pública `intercept + sum(beta_i*v_i) + beta_Z2*PWL_Z2(Z)`. FWIT é `intercept + beta_Z*Z`. O MILP maximiza FOPT com `FWIT <= epsilon_FWIT`.

Para cada (i\in\{6,7,8\}), a binária experimental (y_i) satisfaz

\[
 q_i\le90+(U_i^q-90)y_i,\qquad
 q_i\ge L_i^q+(90-L_i^q)y_i.
\]

Além disso, (\sum_{i=6}^8 y_i\le2) e (q_6+q_7+q_8\le300). Em (q_i=90), ambas as atribuições binárias são permitidas. Todos os domínios originais continuam válidos. WBHP é somente validação física externa e não integra este MILP.

## Implementação e verificação

`solve.py` usa `scipy.optimize.milp`/HiGHS, com 144 variáveis (63 binárias) e 99 linhas no modelo atual. A solução é reavaliada independentemente pelas funções públicas de interpolação e clipping antes da saída JSON. `solver_gap` é o gap relativo informado pelo solver; zero atesta apenas a otimização global deste MILP formulado, não um ótimo físico do reservatório. `model.json` guarda as linhas e os limites em forma legível por máquina, deixando o teto FWIT simbólico. `evidence.json` registra as cinco políticas públicas, uma entrada inviável e resíduos de validação. Erros de execução são gravados como `status: error` no arquivo de saída e resultam em código de processo não zero.
