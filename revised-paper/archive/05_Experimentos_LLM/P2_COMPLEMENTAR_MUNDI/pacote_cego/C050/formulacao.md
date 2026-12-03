# Formulação MILP exata do problema público P2

## Conjuntos, dados e variáveis

Os poços são (i=1,\ldots,8). Todos os coeficientes, domínios, nós e valores de interpolação vêm de `shared/problema_p2_public.json`. A decisão (q_1=79.5); para (i=2,\ldots,8), (q_i\in[\underline q_i,\overline q_i]). Seja (r_i) a vazão realizada, (R=\sum_i r_i), (Q=(\sum_iq_i-600)/20), (Z=(R-600)/20), `own_i=(q_i-80)/20` e `real_i=(r_i-80)/20`.

As únicas restrições públicas de viabilidade para o problema base são os domínios de (q), (\sum_iq_i\le636), (FWIT\le\epsilon_{FWIT}) e as igualdades que definem déficits, clipping e vazões realizadas. A extensão experimental também é aplicada, pois está presente no JSON público. `deficit_bounds` e `realized_bounds` são apenas certificados para constantes Big-M e cobertura dos nós. WBHP é validação externa e não entra no modelo.

## Interpolação linear por partes

Para cada função pública (f\in\{\text{own2_INJECT3},Q2,Z2\}), com nós (a_0<\cdots<a_n) e valores (v_0,\ldots,v_n), criam-se binários (b_j) e contínuas (t_j), (j=0,\ldots,n-1):

\[
\sum_j b_j=1,\qquad 0\le t_j\le b_j,\qquad
x=\sum_j[a_jb_j+(a_{j+1}-a_j)t_j],\qquad
y=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Aplica-se a ((x,y)=(\text{own}_3,\text{own2_INJECT3})), ((Q,Q2)) e ((Z,Z2)). Assim, exatamente um segmento está ativo e o ponto pertence ao gráfico interpolado entre seus extremos. Não há extrapolação nem substituição por funções quadráticas.

## Déficits e clipping

Para cada poço, (d_i) é a expressão `layer1_deficit_models` do JSON com as características acima. Os termos `own2` e `Q2` de `INJECT3` usam as saídas interpoladas. Para modelos vazios, (d_i=0) e (r_i=q_i).

Para modelos não vazios, sejam (L_i,U_i) os limites auxiliares públicos de (d_i). Introduz-se (c_i) e o binário (h_i):

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i h_i,\quad
c_i\le d_i-L_i(1-h_i),\quad r_i=q_i-c_i.
\]

Essas quatro desigualdades dão exatamente (c_i=\max(d_i,0)) para (L_i\le d_i\le U_i), sem impor os limites auxiliares como restrições separadas. Todos os (U_i) públicos são menores que os respectivos mínimos de (q_i). Portanto (\max(d_i,0)<q_i) em todo ponto viável, e (c_i=\operatorname{clip}(d_i,0,q_i)) exatamente. Os limites auxiliares não estreitam o conjunto viável, pois o JSON os certifica como válidos para todo o domínio público.

Os intervalos dos nós cobrem os argumentos viáveis: (\text{own}_3\in[-1.025,3.0125]), (Q\in[-8.95,1.8]), (Z\in[-10.085089006201,1.8]) usando os limites auxiliares de (r) e (\sum q\le636). Nenhuma restrição adicional sobre déficit ou vazão realizada é acrescentada.

## Extensão experimental

Para (i\in\{6,7,8\}), seja (y_i\in\{0,1\}), (T=90), e (\underline q_i,\overline q_i) os domínios públicos:

\[
q_i\le T+(\overline q_i-T)y_i,\qquad
q_i\ge\underline q_i+(T-\underline q_i)y_i,\qquad
\sum_{i=6}^8 y_i\le2,\qquad \sum_{i=6}^8q_i\le300.
\]

Em (q_i=T), ambos os valores binários são permitidos. As restrições experimentais são matemáticas; não representam validação física nova.

## Objetivo e parâmetro

Com os coeficientes públicos (\alpha,\beta_i,\gamma,\delta,\eta):

\[
FOPT=\alpha+\sum_{i=1}^8\beta_i(r_i-80)/20+\gamma Z2,
\qquad FWIT=\delta+\eta Z,
\qquad \max FOPT\quad\text{sujeito a }FWIT\le\epsilon_{FWIT}.
\]

`solve.py` monta esse MILP com `scipy.optimize.milp`/HiGHS. A interface é `python3 solve.py --epsilon VALUE --output FILE`; a saída contém status, parâmetro, (q,r,R,FOPT,FWIT), gap relativo do solver e os binários experimentais. Para inviabilidade, os campos de solução são `null` e o status é `infeasible`.
