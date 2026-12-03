# Formulação MILP exata do problema público P2 v3

Fonte única dos dados: `shared/problema_p2_public.json`. A extensão experimental presente nesse arquivo é aplicável. `epsilon_FWIT` é parâmetro de entrada. Não há chamada a simulador físico.

## Variáveis e funções

Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit, (c_i) o déficit limitado e (r_i=q_i-c_i) a vazão realizada. (R=\sum_i r_i), (Q=(\sum_i q_i-600)/20), (o_i=(q_i-80)/20), (Z=(R-600)/20) e (a_i=(r_i-80)/20).

Fixar (q_1=79.5); aplicar os domínios públicos aos demais (q_i); impor (\sum_i q_i\le636). Os déficits são **exatamente** as combinações de intercepto, (o_i), (Q), `own2_INJECT3` e `Q2` dadas em `layer1_deficit_models`. Coeficientes ausentes valem zero. `own2_INJECT3` e `Q2` são as interpolações lineares dos pares de nós públicos, sem extrapolação.

Para uma função PWL com nós ((x_j,v_j)), (j=0,\ldots,n), introduzir, para cada segmento (j<n), (s_j\in\{0,1\}) e (0\le t_j\le s_j). Impor

\[
\sum_j s_j=1,\qquad
x=\sum_j[x_js_j+(x_{j+1}-x_j)t_j],\qquad
f=\sum_j[v_js_j+(v_{j+1}-v_j)t_j].
\]

Essa construção representa a união exata dos segmentos fechados, inclusive os nós compartilhados. É aplicada a `own2_INJECT3`, `Q2` e `Z2`. Os valores tabulados são usados como fornecidos, sem substituição por quadráticas.

Os limites públicos de déficit certificam (d_i^{\max}<q_i^{\min}) para todo poço com déficit não nulo. Portanto, em todo ponto admissível, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). Com (L_i,U_i) de `deficit_bounds` e (b_i\in\{0,1\}), a representação exata é

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le d_i-L_i(1-b_i),\quad c_i\le U_i b_i,\quad r_i=q_i-c_i.
\]

Para poços com modelo de déficit vazio, (d_i=0) e (r_i=q_i). `deficit_bounds` serve somente aos coeficientes Big-M acima. `realized_bounds` não é imposto. O domínio de cada função PWL vem de seus segmentos e da própria definição da função, sem restrição adicional.

As saídas são

\[
FOPT=\beta_0+\sum_{i=1}^8\beta_i a_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),\qquad
FWIT=\gamma_0+\gamma_Z Z.
\]

Maximizar `FOPT` sujeito a `FWIT <= epsilon_FWIT`.

## Extensão experimental

Para (i\in\{6,7,8\}), introduzir (y_i\in\{0,1\}). Com limite inferior (l_i), superior (u_i) e limiar (T=90):

\[
q_i\le T+(u_i-T)y_i,\qquad
q_i\ge l_i+(T-l_i)y_i,\qquad
\sum_{i=6}^8 y_i\le2,\qquad
q_6+q_7+q_8\le300.
\]

Em (q_i=90), ambos os valores binários são permitidos. Todos os domínios originais continuam ativos. `regimes` informa os valores (y_i) efetivamente escolhidos pelo solver.

## Escopo numérico e saída

`solve.py` usa `scipy.optimize.milp` (HiGHS), com alvo de gap relativo (10^{-9}). A formulação algébrica é exata para os números tabulados; a solução computacional obedece às tolerâncias de ponto flutuante do solver. `solver_gap` é o gap relativo retornado por ele. `R` é o total realizado (\sum_i r_i); `requested` e `realized` são mapas por poço. Se não houver solução, os campos numéricos recebem `null` e `status` descreve o resultado. WBHP de 420 bar permanece exclusivamente para validação física externa.
