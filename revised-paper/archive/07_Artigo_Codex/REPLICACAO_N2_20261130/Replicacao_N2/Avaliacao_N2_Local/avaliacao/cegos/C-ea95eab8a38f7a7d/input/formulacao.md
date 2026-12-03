# Formulação MILP do problema público P2

Fonte única dos parâmetros: `shared/problema_p2_public.json`. O modelo maximiza FOPT para o parâmetro de entrada `epsilon_FWIT`. Todas as grandezas são as unidades do arquivo público.

## Variáveis e conjunto viável

Para cada poço (i), (q_i) é a taxa solicitada, (d_i) o déficit, (e_i) o déficit efetivamente cortado e (r_i=q_i-e_i) a taxa realizada. `INJECT1` é fixo em 79,5; os outros (q_i) respeitam seus intervalos públicos. Impõe-se (sum_i q_i\le636). As únicas restrições adicionais sobre as decisões são FWIT (le\epsilon_{FWIT}) e, quando presentes no JSON, as restrições experimentais descritas abaixo.

As características são (Q=(\sum_iq_i-600)/20), (\mathrm{own}_i=(q_i-80)/20), (R=\sum_i r_i), (Z=(R-600)/20) e (\mathrm{real}_i=(r_i-80)/20). Os déficits são exatamente as expressões de `layer1_deficit_models`; para `INJECT3`, `own2` e `Q2` são os valores das funções interpoladas publicadas. Chaves ausentes têm coeficiente zero.

O corte público é (e_i=\operatorname{clip}(d_i,0,q_i)). Para cada poço, a cota superior pública (U_i) de `deficit_bounds` é estritamente menor que a menor taxa (q_i) permitida. Logo (d_i<q_i) em todo o conjunto viável e o mesmo corte é (e_i=\max(0,d_i)). Com binária (h_i), (L_i,U_i) servem **apenas** como constantes Big M:

\[
e_i\ge0,\quad e_i\ge d_i,\quad
e_i-d_i\le\max(0,-L_i)(1-h_i),\quad
e_i\le\max(0,U_i)h_i,\quad h_i\in\{0,1\}.
\]

Nenhuma cota de `deficit_bounds` ou `realized_bounds` é imposta diretamente como restrição de viabilidade. As quatro desigualdades representam o gráfico exato de (\max(0,d_i)) com as cotas válidas fornecidas.

## Interpolação linear exata

Cada função `own2_INJECT3`, `Q2` e `Z2` usa **seus nós e valores públicos**. Para cada intervalo (j), (b_j\in\{0,1\}) e (0\le t_j\le b_j), com (\sum_j b_j=1). Para argumento (x) e saída (v):

\[
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\qquad
v=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Isso seleciona um segmento e interpola nele sem extrapolação. Os valores públicos não são substituídos por quadráticas.

## Produção, água e objetivo

Se (a_i) são os coeficientes `r1` a `r8` e (g(Z)) a PWL `Z2`,

\[
\mathrm{FOPT}=a_0+\sum_i a_i(r_i-80)/20+a_{Z2}g(Z),\qquad
\mathrm{FWIT}=w_0+w_Z Z.
\]

O objetivo é maximizar FOPT, sujeito a FWIT (≤\epsilon_{FWIT}). O parâmetro é recebido por `--epsilon`; não é arredondado nem substituído por uma política fixa.

## Extensão experimental pública

Para (i\in\{6,7,8\}), a binária (y_i) define o regime de solicitação com limiar (T=90):

\[
q_i\le T+(u_i-T)y_i,\qquad
q_i\ge l_i+(T-l_i)y_i.
\]

Com (y_i=0), (q_i\le T); com (y_i=1), (q_i\ge T). A igualdade admite ambos. Também se impõem (\sum_i y_i\le2) e (q_6+q_7+q_8\le300). Os domínios originais continuam válidos. Essas restrições são matemáticas experimentais; o limite WBHP de 420 bar permanece somente validação física externa e não aparece no MILP.

## Solução e saída

`solve.py` constrói as matrizes MILP e usa `scipy.optimize.milp` (HiGHS). A saída JSON só é gravada quando há solução ótima. `requested` vem das variáveis resolvidas; `realized`, `R`, `FOPT` e `FWIT` são reavaliados com as funções públicas no ponto reportado e conferidos contra a solução do MILP. `solver_gap` é o gap relativo informado pelo solver. Problema inviável ou falha do solver produz erro e código de saída não zero.
