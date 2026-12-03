# Formulação MILP exata do problema público P2

## Conjunto viável e funções

Seja (I=\{1,\ldots,8\}). A variável (q_1=79.5); para (i=2,\ldots,8), (q_i) pertence ao intervalo publicado para o respectivo poço. A única restrição agregada de vazão solicitada é 
\(\sum_i q_i\le636\). Definem-se

\[
Q=(\sum_i q_i-600)/20,\qquad o_i=(q_i-80)/20.
\]

Os déficits são exatamente as expressões afins de `layer1_deficit_models`, com os dois termos adicionais publicados para INJECT3:

\[
d_i=a_i+b_i o_i+c_i Q+
\mathbf1_{i=3}\bigl(h_i P_{\rm own2}(o_3)+k_i P_{Q2}(Q)\bigr).
\]

Coeficientes ausentes são zero. Cada (P) é a interpolação **linear entre os nós e valores publicados**, sem extrapolação. Define-se (r_i=q_i-\operatorname{clip}(d_i,0,q_i)\), (R=\sum_i r_i\), (Z=(R-600)/20\) e (v_i=(r_i-80)/20\). As funções de saída são

\[
FOPT=A+\sum_i B_i v_i+C P_{Z2}(Z),\qquad FWIT=D+E Z,
\]

com todos os coeficientes de `layer2`. O MILP maximiza (FOPT) sujeito a (FWIT\le\epsilon_{FWIT}\).

## Grafo da interpolação

Para cada função (P) com nós ((x_j,y_j)), um binário (b_j) e uma fração contínua (t_j) por segmento consecutivo satisfazem

\[
\sum_j b_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
P(x)=\sum_j[y_jb_j+(y_{j+1}-y_j)t_j].
\]

Logo, exatamente um segmento é selecionado e seu valor é a interpolação linear pública, inclusive nos extremos. Os segmentos adjacentes podem representar o mesmo nó sem alterar o valor. `model.json` contém todas as linhas e variáveis desta formulação com o limite de FWIT marcado pelo parâmetro `epsilon_FWIT`.

## Clipping exato

Os limites públicos válidos de déficit fornecem (L_i\le d_i\le U_i\). Para todos os poços, (U_i<\min q_i\); portanto, no conjunto viável publicado, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\). Esta identidade não acrescenta uma restrição. Para (L_i<0<U_i), a variável (c_i=\max(d_i,0)\) usa um binário (h_i):

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le d_i-L_i(1-h_i),\quad c_i\le U_i h_i,
\quad h_i\in\{0,1\}.
\]

Em poços cujo déficit é identicamente zero, usa-se (c_i=d_i=0\). O código amplia (L_i,U_i) em (10^{-7}) para fora, absorvendo o arredondamento decimal dos limites publicados. Esses limites são usados somente para constantes válidas da disjunção; não são impostos como restrições adicionais sobre (d_i). Os `realized_bounds` também não são impostos. (r_i=q_i-c_i\).

## Extensão experimental e solução

Se `experimental_extension` estiver presente no JSON público, o modelo inclui os binários de regime, a cardinalidade, a capacidade de grupo e a condição de limiar definidos ali. Com (y_i=0\), (q_i\le T\); com (y_i=1\), (q_i\ge T\). As duas implicações usam somente os limites do domínio de (q_i). Os binários são emitidos em `regimes`. A instância pública atual não contém essa extensão.

`python3 solve.py --epsilon VALUE --output FILE` usa SciPy/HiGHS com tolerância relativa de gap (10^{-8}). `solver_gap` é o gap relativo informado pelo solver. `status` é `optimal` quando o solver comprova otimalidade; caso exista incumbente e o limite de tempo seja atingido, é `limit_reached`. Na ausência de solução, o programa falha explicitamente. WBHP é apenas validação física externa e não integra o MILP.
