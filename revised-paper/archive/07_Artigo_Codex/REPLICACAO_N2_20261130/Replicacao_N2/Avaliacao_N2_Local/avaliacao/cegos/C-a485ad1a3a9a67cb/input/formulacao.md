# Formulação MILP exata do problema público P2 v3

## Fonte e escopo

O único dado do modelo é `shared/problema_p2_public.json`. A função objetivo é maximizar FOPT, com `FWIT <= epsilon_FWIT`. A extensão experimental de regimes do próprio JSON é aplicada. WBHP é somente validação física externa e não entra no MILP. Os intervalos `deficit_bounds` e `realized_bounds` não são restrições de viabilidade.

## Variáveis e definições

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. (q_1=79{,}5); os demais (q_i) pertencem exatamente aos domínios públicos. Defina (S=\sum_i q_i), (R=\sum_i r_i), (Q=(S-600)/20), (Z=(R-600)/20) e (o_i=(q_i-80)/20). Impõe-se (S\le636).

As funções `own2_INJECT3`, `Q2` e `Z2` são os **gráficos lineares interpolados** entre nós e valores públicos. Para cada função (v=P(x)), com segmentos (j=0,\ldots,n-2), introduzem-se binários (a_j) e frações contínuas (t_j):

\[
\sum_j a_j=1,\quad 0\le t_j\le a_j,\quad
x=\sum_j[x_j a_j+(x_{j+1}-x_j)t_j],\quad
v=\sum_j[v_j a_j+(v_{j+1}-v_j)t_j].
\]

Isto representa exatamente a união dos segmentos fechados, inclusive os nós compartilhados. Não há extrapolação nem substituição por (x^2).

## Déficits e clipping

Cada déficit (d_i) é a combinação afim indicada em `layer1_deficit_models`, usando (o_i), (Q), (P(o_3)) e (P(Q)) quando seus coeficientes existem. Para os modelos vazios, (d_i=0) e (r_i=q_i).

Para os cinco modelos não vazios, os limites auxiliares públicos (L_i<0<U_i) satisfazem (U_i<\min q_i). Portanto, em todo o domínio original, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). Com (c_i=\max(d_i,0)) e binário (b_i), a formulação é:

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i b_i,\quad
c_i\le d_i-L_i(1-b_i),\quad r_i=q_i-c_i.
\]

Os valores (L_i,U_i) aparecem somente como coeficientes Big-M; não se impõem (L_i\le d_i\le U_i) nem limites extras em (r_i). Como os limites auxiliares são válidos em todo o conjunto público, o clipping superior em (q_i) é redundante por consequência matemática, sem alterar o conjunto viável.

## Indicadores e objetivo

Com (p_Z=P(Z)), (\rho_i=(r_i-80)/20) e os coeficientes públicos (\beta):

\[
\mathrm{FOPT}=\beta_0+\sum_{i=1}^8\beta_i\rho_i+\beta_{Z2}p_Z,
\qquad \mathrm{FWIT}=\gamma_0+\gamma_Z Z.
\]

Impõem-se `FWIT <= epsilon_FWIT` e maximiza-se FOPT. O gap informado é o gap relativo certificado pelo HiGHS para o **MILP formulado**, não uma alegação de ótimo físico global.

## Extensão experimental pública

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}) e (T=90), com domínio original ([l_i,u_i]):

\[
q_i\le T+(u_i-T)y_i,\qquad
q_i\ge l_i+(T-l_i)y_i,\qquad
\sum_{i=6}^8 y_i\le2,\qquad
\sum_{i=6}^8 q_i\le300.
\]

Em (q_i=90), ambos os valores de (y_i) são permitidos. O campo `regimes` relata os valores binários da solução. Essas restrições são experimentais e matemáticas; não representam nova validação física.

## Implementação e verificação

`python3 solve.py --epsilon VALOR --output ARQUIVO` resolve com `scipy.optimize.milp`/HiGHS. A saída reconstrói (d_i,r_i,R,\mathrm{FOPT},\mathrm{FWIT}) diretamente das fórmulas públicas e registra resíduos em `verification`. Casos inviáveis e erros retornam `status` próprio e campos de solução nulos. `model.json` registra as equações, os dados públicos usados e a proveniência; `evidence.json` registra as execuções de verificação.
