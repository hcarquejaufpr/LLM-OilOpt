# Formulação MILP pública P2 v3

Fonte única: `shared/problema_p2_public.json`. Esta formulação otimiza o surrogate matemático público. `WBHP = 420 bar` pertence apenas à validação física externa.

## Variáveis e domínio

Para cada poço (i\in\{1,\ldots,8\}\), (q_i\) é a vazão solicitada e (r_i\) é a realizada. (q_1=79.5\); para (i=2,\ldots,8\), os limites inferiores e superiores são exatamente os de `decision_variables.domains`. Impõe-se (\sum_i q_i\le636\). Defina (Q=(\sum_i q_i-600)/20\), (Z=(\sum_i r_i-600)/20\) e (o_i=(q_i-80)/20\).

## Interpolação linear exata

Cada função PWL pública (`own2_INJECT3`, `Q2`, `Z2`) é representada pelo grafo dos nós publicados. Para seus intervalos (j=0,\ldots,n-2\), use binárias (b_j\) e distâncias (t_j\):

\[
\sum_j b_j=1,\qquad 0\le t_j\le(x_{j+1}-x_j)b_j,
\]
\[
x=\sum_j(x_jb_j+t_j),\qquad
v=\sum_j\left[y_jb_j+\frac{y_{j+1}-y_j}{x_{j+1}-x_j}t_j\right].
\]

Assim, (v\) é exatamente a interpolação linear entre nós consecutivos, inclusive nas extremidades, sem extrapolação. Nenhuma função PWL é substituída por quadrática.

## Déficit e clipping

Seja (d_i\) a expressão de `layer1_deficit_models`, com coeficientes ausentes iguais a zero:

\[
d_i=a_i+b_i o_i+c_iQ+u_i\operatorname{PWL}_{own2}(o_3)
+v_i\operatorname{PWL}_{Q2}(Q).
\]

Os dois últimos termos só existem para `INJECT3`. Para os poços de modelo vazio, (d_i=0\) e (r_i=q_i\). Nos demais, o limite superior auxiliar publicado de (d_i\) é menor que o limite inferior de (q_i\); portanto (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\) em todo o domínio. Use (c_i=\max(d_i,0)\), binária (h_i\), e os limites auxiliares publicados (L_i,U_i\):

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i h_i,\quad
c_i\le d_i-L_i(1-h_i),\quad r_i=q_i-c_i.
\]

Os limites `deficit_bounds` fornecem somente constantes Big-M válidas; `realized_bounds` são metadados auxiliares. Nenhum deles é imposto como restrição adicional.

## Objetivo e restrição paramétrica

\[
\max FOPT=501555.5938340376+\sum_{i=1}^8\beta_i(r_i-80)/20
-167.73716538798362\operatorname{PWL}_{Z2}(Z),
\]

com (\beta_i\) de `layer2.FOPT.coefficients`. Também

\[
FWIT=2159936.0100392425+71980.73309472566Z\le\epsilon_{FWIT}.
\]

O código lê todos os coeficientes, nós e limites do JSON público. A constante do objetivo não afeta o argmax e é somada no resultado reportado. A expressão de FWIT é rearranjada linearmente no solver, preservando sua semântica.

## Extensão experimental pública

Para (i\in\{6,7,8\}\), (y_i\in\{0,1\}\):

\[
q_i\le90+(\overline q_i-90)y_i,\qquad
q_i\ge\underline q_i+(90-\underline q_i)y_i,
\]
\[
\sum_{i=6}^8 y_i\le2,\qquad \sum_{i=6}^8q_i\le300.
\]

Em (q_i=90\), ambos os regimes continuam possíveis. Estas restrições vêm de `experimental_extension` e são apenas matemáticas.

## Implementação e limites

`solve.py` constrói o MILP e usa `scipy.optimize.milp` (HiGHS). O comando é `python3 solve.py --epsilon VALUE --output FILE`. A saída inclui as vazões, (R=\sum_i r_i\), FOPT, FWIT, status, gap e regimes. `optimal` e `solver_gap` referem-se somente ao MILP formulado. Não implicam ótimo físico global. Casos inviáveis ou erro do solver são escritos como resultados estruturados e encerram o processo com código diferente de zero.
