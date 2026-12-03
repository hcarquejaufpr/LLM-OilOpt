# Formulação MILP exata do problema público P2

Fonte: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). O parâmetro de cada execução é `epsilon_FWIT`.

## Variáveis e domínio

Para cada poço (i), (q_i) é a injeção solicitada e (r_i) a realizada. (q_1=79.5); os outros (q_i) respeitam exatamente os intervalos em `decision_variables.domains`. A única restrição de capacidade é (∑_i q_i\le636). Defina

\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
Z=(\sum_ir_i-600)/20,\quad a_i=(r_i-80)/20.
\]

As funções denominadas `own2_INJECT3`, `Q2` e `Z2` são **interpolantes lineares dos nós públicos**, não quadrados analíticos. Seja (P_k(x)) cada um desses interpolantes. Para cada segmento (j=0,\ldots,n_k-2), introduza (y_{kj}\in\{0,1\}) e (0\le t_{kj}\le y_{kj}), com

\[
\sum_jy_{kj}=1,\quad
x=\sum_j[x_{kj}y_{kj}+(x_{k,j+1}-x_{kj})t_{kj}],\quad
P_k(x)=\sum_j[v_{kj}y_{kj}+(v_{k,j+1}-v_{kj})t_{kj}].
\]

Isso representa exatamente o gráfico de cada interpolante, inclusive nos nós compartilhados. Os nós extremos cobrem os argumentos possíveis; não há extrapolação.

## Déficits e clipping

Para cada poço, (d_i) é a expressão de `layer1_deficit_models`, com `own2` substituído por (P_{own2}(o_3)) e `Q2` por (P_{Q2}(Q)). Por exemplo,

\[
d_3=\alpha_3+\beta_{o,3}o_3+\beta_{Q,3}Q+
\beta_{o2,3}P_{own2}(o_3)+\beta_{Q2,3}P_{Q2}(Q).
\]

Nos poços 2, 4 e 5 o déficit é zero. Para os outros, defina (c_i=\max(d_i,0)) com binária (b_i) e constantes (L_i,U_i) de `deficit_bounds`:

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i b_i,\quad
c_i\le d_i-L_i(1-b_i),\quad b_i\in\{0,1\}.
\]

Os limites públicos são certificados como válidos sobre o domínio das decisões e a capacidade. Para cada poço com déficit, (U_i<\min q_i). Assim, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)=c_i) em **todo** ponto viável, e a igualdade exigida é (r_i=q_i-c_i). Para os poços sem déficit, (r_i=q_i). Os limites `deficit_bounds` servem somente como constantes Big M; `realized_bounds` não entra no modelo. Nenhum desses limites é imposto como restrição adicional sobre (d_i) ou (r_i).

## Objetivo e restrição epsilon

Com os coeficientes públicos, o modelo define

\[
FOPT=\alpha_F+\sum_{i=1}^8\beta_i a_i+\beta_{Z2}P_{Z2}(Z),\qquad
FWIT=\alpha_W+\beta_Z Z.
\]

Maximiza-se (FOPT) sujeito a (FWIT\le\epsilon_{FWIT}). `WBHP_limit_bar` é somente validação física externa e não é restrição do MILP. O horizonte de 3600 dias está incorporado nos coeficientes públicos; não é multiplicado de novo.

`solve.py` gera o MILP para o epsilon recebido, resolve com SciPy/HiGHS, e recalcula os resultados pelas funções públicas para verificar a solução. `model.json` contém a matriz esparsa em formato de linhas, com coeficientes, domínios e dados fonte, para a instância P1. A formulação parametrizada é idêntica nas outras instâncias, exceto pelo lado direito de `epsilon_FWIT_scaled`. Escalar a igualdade de FWIT, a desigualdade epsilon e o objetivo por constantes positivas não altera o conjunto viável nem o ótimo.

Execução: `python3 solve.py --epsilon 1943993.810755 --output resultado.json`. O campo `regimes` vale 1 quando o ramo positivo do déficit é selecionado; poços sem déficit têm 0. Em (d_i=0), ambos os ramos representam o mesmo valor.
