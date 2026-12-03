# Formulação MILP pública P2

Fonte única: `shared/problema_p2_public.json`. O modelo maximiza FOPT para um valor fornecido de `epsilon_FWIT`. Todas as funções PWL abaixo são interpolações **lineares** dos nós e valores públicos, sem extrapolação nem substituição por quadráticas. A formulação é exata em aritmética real; a solução computacional respeita as tolerâncias numéricas do HiGHS.

Sejam (q_i) as vazões solicitadas e (r_i) as realizadas. Os domínios públicos de (q_i), (q_1=79.5) e (sum_iq_i\le636) são impostos. Definem-se (Q=(\sum_iq_i-600)/20), (u_i=(q_i-80)/20), (R=\sum_i r_i), (Z=(R-600)/20), e (v_i=(r_i-80)/20).

## Gráfico PWL exato

Para cada função pública (f) com nós ordenados ((x_j,y_j)), há uma binária (s_j) e uma fração contínua (a_j) por segmento (j):

\[
\sum_js_j=1,\quad 0\le a_j\le s_j,\quad
x=\sum_j[x_js_j+(x_{j+1}-x_j)a_j],\quad
y=\sum_j[y_js_j+(y_{j+1}-y_j)a_j].
\]

Assim, ((x,y)) pertence exatamente a um segmento, inclusive seus extremos compartilhados. Aplicado a `own2_INJECT3` em (u_3), `Q2` em (Q), e `Z2` em (Z). Os valores fornecidos são usados literalmente; a coincidência aproximada com (x^2) não muda a função.

## Déficit e recorte

Para cada poço, (d_i) é a expressão afim em (Q,u_i) e, no poço 3, também nos valores PWL de `own2_INJECT3` e `Q2`, com os coeficientes públicos. Coeficientes ausentes são zero. Primeiro (c_i=\max(d_i,0)), depois (t_i=\min(c_i,q_i)), e (r_i=q_i-t_i).

Com (M=1000) e binárias (p_i,b_i), as linhas implementadas são:

\[
c_i\ge d_i,\ c_i\ge0,\ c_i\le d_i+M(1-p_i),\ c_i\le Mp_i;
\]
\[
t_i\le c_i,\ t_i\le q_i,\ t_i\ge c_i-M(1-b_i),\ t_i\ge q_i-Mb_i.
\]

A primeira família obriga (c_i=\max(d_i,0)). A segunda obriga (t_i=\min(c_i,q_i)). Como (q_i\le147) e a aritmética intervalar sobre os domínios públicos dá (|d_i|<7) para todos os poços, (M=1000) é válido. Nenhum limite auxiliar de `deficit_bounds` ou `realized_bounds` é acrescentado à região viável.

## Objetivo e restrição parametrizada

\[
\mathrm{FOPT}=501555.5938340376+\sum_{i=1}^8\beta_i v_i-167.73716538798362\,\operatorname{PWL}_{Z2}(Z),
\]

com os oito (\beta_i) do arquivo público. Ainda,

\[
\mathrm{FWIT}=2159936.0100392425+71980.73309472566Z,
\quad \mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}.
\]

Maximiza-se FOPT. O limite WBHP é apenas validação física externa e não aparece no MILP. Gap zero certifica o MILP formulado, não um ótimo físico global.

## Extensão experimental pública

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}), (L_i\le q_i\le U_i):

\[
q_i\le90+(U_i-90)y_i,\quad
q_i\ge L_i+(90-L_i)y_i,\quad
\sum_{i=6}^8y_i\le2,\quad
\sum_{i=6}^8q_i\le300.
\]

Em (q_i=90), ambas as escolhas binárias são viáveis. Os domínios originais permanecem. A saída `regimes` registra a escolha realizada pelo solver.

## Interface

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, para esta versão experimental, `regimes`. Requer Python 3, NumPy e SciPy com HiGHS. Em caso inviável ou erro do solver, o programa grava o estado e a mensagem, mantém os campos de solução com valor `null` e retorna código não zero.
