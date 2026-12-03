# Formulação MILP exata para P2 público

Os dados numéricos e a ordem dos poços vêm de `shared/problema_p2_public.json`. O parâmetro de execução é `epsilon_FWIT`. A função objetivo é maximizar `FOPT`.

## Variáveis e domínio público

Para cada poço (i=1,\ldots,8), (q_i) é a vazão solicitada, (d_i) o déficit, (t_i=\max(d_i,0)) e (r_i) a vazão realizada. (q_1=79.5); os intervalos dos outros (q_i) são exatamente os intervalos públicos. A única capacidade solicitada é (\sum_i q_i\le636). Definem-se

\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_i r_i,\quad Z=(R-600)/20.
\]

Não há restrição de WBHP. `deficit_bounds` e `realized_bounds` não são restrições de viabilidade.

## Interpolação linear exata

Para uma tabela pública com nós ((x_j,v_j)), (j=0,\ldots,n), introduzem-se (b_j\in\{0,1\}) e (0\le\theta_j\le1) para cada segmento (j<n):

\[
\sum_{j<n}b_j=1,\quad \theta_j\le b_j,\quad
x=\sum_{j<n}(x_jb_j+(x_{j+1}-x_j)\theta_j),\quad
y=\sum_{j<n}(v_jb_j+(v_{j+1}-v_j)\theta_j).
\]

Isso representa exatamente o gráfico da interpolação entre nós consecutivos, inclusive nos nós compartilhados. Não há extrapolação. O modelo aplica essa construção às três tabelas `own2_INJECT3`, `Q2` e `Z2`; seus valores são (P_o), (P_Q) e (P_Z). Os valores publicados das tabelas são usados literalmente; quadrados analíticos não substituem a interpolação.

## Camada de déficits e clipping

Cada (d_i) é a soma dos termos existentes em `layer1_deficit_models`: intercepto, coeficiente de (o_i), coeficiente de (Q), e, para `INJECT3`, coeficientes de (P_o) e (P_Q). Entradas ausentes valem zero.

Para representar (t_i=\max(d_i,0)), use (a_i\in\{0,1\}), (L_i,U_i) de `deficit_bounds`, (M_i^- = \max(0,-L_i)+10^{-8}) e (M_i^+=\max(0,U_i)+10^{-8}):

\[
t_i\ge0,\quad t_i\ge d_i,\quad
t_i\le d_i+M_i^-(1-a_i),\quad t_i\le M_i^+a_i.
\]

Os limites públicos de déficit servem apenas à escolha de (M); nenhuma desigualdade (L_i\le d_i\le U_i) é adicionada. Para todos os poços, (U_i) é estritamente menor que o limite inferior público de (q_i). Logo, em todo ponto do domínio, (t_i<q_i) e (\operatorname{clip}(d_i,0,q_i)=t_i). Assim, (r_i=q_i-t_i) reproduz exatamente a definição pública, sem impor uma restrição extra ao déficit ou à vazão realizada.

## Camada de objetivos e restrição epsilon

Com (f_i=(r_i-80)/20), os coeficientes publicados definem

\[
FOPT=c_0+\sum_{i=1}^8c_i f_i+c_ZP_Z,\qquad
FWIT=w_0+w_Z Z.
\]

O modelo maximiza (FOPT) sujeito a (FWIT\le\epsilon_{FWIT}). `model.json` contém a matriz MILP, com essa única cota representada como parâmetro. `solve.py` recompõe os valores reportados diretamente das funções públicas e verifica sua concordância com a solução da matriz.

## Extensão experimental, quando presente

Se `experimental_extension` existir, para cada poço listado há (y_i\in\{0,1\}), limiar (T), e limites públicos (l_i,u_i):

\[
q_i\ge l_i+(T-l_i)y_i,\quad
q_i\le T+(u_i-T)y_i,\quad
\sum_i y_i\le\texttt{max_high_regimes},\quad
\sum_iq_i\le\texttt{group_capacity}.
\]

Essas condições admitem igualdade ao limiar nos dois regimes, como especificado no teste público. A saída inclui `regimes` somente nessa situação.

## Interface

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT` e `solver_gap`. O resolvedor é HiGHS via `scipy.optimize.milp`; o gap informado é o gap relativo certificado pelo resolvedor.
