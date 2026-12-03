# Formulação MILP pública P2 v3

Fonte única: `shared/problema_p2_public.json`. O parâmetro de entrada é
`epsilon_FWIT`. O modelo maximiza FOPT. `WBHP` é validação externa e não entra
no MILP. Nenhum conjunto privado, simulação física ou ajuste é usado.

## Variáveis e conjunto viável

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada.
(q_1=79{,}5); os demais (q_i) respeitam exatamente os domínios públicos.

\[
\sum_i q_i\le636,\quad Q=(\sum_i q_i-600)/20,\quad
R=\sum_i r_i,\quad Z=(R-600)/20.
\]

Definem-se (o_i=(q_i-80)/20) e (v_i=(r_i-80)/20). Os déficits são exatamente
os modelos lineares públicos, exceto os termos `own2_INJECT3` e `Q2`, que são
as interpolações lineares dos nós públicos. Coeficientes ausentes valem zero.
Assim, (d_i=a_i+b_i o_i+c_iQ), acrescido para INJECT3 de
(e_3P_{own2}(o_3)+f_3P_{Q2}(Q)), com os coeficientes do JSON.

\[
r_i=q_i-\operatorname{clip}(d_i,0,q_i),\qquad
\operatorname{clip}(d,0,q)=\min\{\max\{d,0\},q\}.
\]

Os limites públicos de déficit servem **apenas** para constantes válidas da
disjunção. Para cada poço com déficit não nulo, o limite superior (U_i) é
menor que o menor (q_i) do domínio. Logo, em todo o conjunto viável,
`clip(d_i,0,q_i)=max(d_i,0)`; o ramo (d_i\ge q_i) é impossível. Essa redução
preserva a função de clipping, sem impor `deficit_bounds` como restrições.
Com (L_i\le d_i\le U_i), binário (b_i), e (t_i=\max(d_i,0)):

\[
t_i\ge0,\quad t_i\ge d_i,\quad t_i\le U_i b_i,\quad
t_i\le d_i-L_i(1-b_i),\quad r_i=q_i-t_i.
\]

Os limites (L_i,U_i) recebem folga numérica de (10^{-8}) no código. Poços
com déficit identicamente zero usam (r_i=q_i). Os `realized_bounds` públicos
não são adicionados ao modelo.

## Interpolação exata

Para qualquer tabela pública com nós ((x_j,f_j)), para cada intervalo
consecutivo (j) há um binário (s_j) e uma posição (h_j\in[0,s_j]):

\[
\sum_j s_j=1,\quad
x=\sum_j[x_js_j+(x_{j+1}-x_j)h_j],\quad
P(x)=\sum_j[f_js_j+(f_{j+1}-f_j)h_j].
\]

Isso representa exatamente o gráfico interpolado entre os nós, incluindo
extremos e quebras, sem extrapolação nem substituição por quadrática. A mesma
construção é usada para `own2_INJECT3`, `Q2` e `Z2`.

## Funções de saída e otimização

\[
FOPT=501555.5938340376+\sum_{i=1}^8\beta_i v_i
 -167.73716538798362P_{Z2}(Z),
\]

onde \(\beta_i\) são exatamente os oito coeficientes `r1`–`r8` do JSON.

\[
FWIT=2159936.0100392425+71980.73309472566 Z,
\qquad FWIT\le\epsilon_{FWIT}.
\]

O objetivo é `max FOPT`. O código minimiza seu negativo, omitindo apenas
constantes que não alteram o argmax. `solver_gap` é o gap relativo certificado
pelo HiGHS. O ótimo é global **do MILP formulado**, sujeito à tolerância do
solver, e não constitui afirmação sobre um ótimo físico do reservatório.

## Extensão experimental pública

Para cada (i\in\{6,7,8\}), o binário (y_i) seleciona o regime em 90:

\[
q_i\le90+(u_i-90)y_i,\qquad
q_i\ge l_i+(90-l_i)y_i,\qquad
\sum y_i\le2,\qquad q_6+q_7+q_8\le300.
\]

Em (q_i=90), ambos os valores de (y_i) são válidos. (l_i,u_i) são os
domínios originais, que continuam ativos. Trata-se apenas da restrição
matemática experimental especificada no arquivo público.

## Execução

`python3 solve.py --epsilon VALUE --output FILE` escreve JSON com `status`,
`epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e,
quando a extensão consta da entrada pública, `regimes`. Um erro de solver
produz saída não zero e não é convertido em solução válida.
