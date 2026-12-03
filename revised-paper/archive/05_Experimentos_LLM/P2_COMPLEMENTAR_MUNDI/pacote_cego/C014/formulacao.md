# Formulação MILP exata do problema P2 público

A instância e todos os coeficientes, domínios e nós de interpolação vêm de `shared/problema_p2_public.json`. O parâmetro é `epsilon_FWIT`. A função objetivo é maximizar `FOPT`. A implementação está em `solve.py` e usa `scipy.optimize.milp` (HiGHS).

## Variáveis e domínio original

Para cada poço (i), (q_i) é a vazão solicitada. Fixamos (q_1=79.5), mantemos os sete intervalos de `decision_variables.domains` e impomos somente a capacidade solicitada (sum_i q_i\le636). Definimos

\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,
\quad R=\sum_ir_i,\quad Z=(R-600)/20,\quad a_i=(r_i-80)/20.
\]

## Gráfico exato da interpolação linear

Para cada uma das três tabelas públicas (`own2_INJECT3`, `Q2`, `Z2`), sejam ((x_j,v_j)) seus nós consecutivos. Para cada segmento (j), usamos (y_j\in\{0,1\}) e (0\le t_j\le(x_{j+1}-x_j)y_j), com

\[
\sum_jy_j=1,\qquad
x=\sum_j(x_jy_j+t_j),\qquad
p=\sum_j\left[v_jy_j+\frac{v_{j+1}-v_j}{x_{j+1}-x_j}t_j\right].
\]

Aplicamos esse gráfico a (x=o_3,Q,Z), respectivamente. Assim `own2`, `Q2` e `Z2` são **interpolantes lineares por partes dos valores públicos**, inclusive nos nós. Nenhuma potência quadrática substitui as tabelas. Não há extrapolação. Os intervalos dos nós abrangem os argumentos do domínio original; seus limites não são novos limites operacionais.

## Déficit e recorte

Para cada poço, (d_i) é exatamente a expressão de `layer1_deficit_models`: intercepto, termos `own` e `Q` e, quando presentes, os valores interpolados `own2` e `Q2` com os respectivos coeficientes. Expressão vazia significa (d_i=0).

O limite superior público de cada déficit é menor que o limite inferior de (q_i). Portanto, em todo ponto admissível, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). Para os cinco poços com déficit não vazio, introduzimos (z_i\in\{0,1\}) e perda (\ell_i\ge0). Se (L_i,U_i) são os `deficit_bounds` públicos, ligeiramente alargados em (10^{-7}) para absorver arredondamento decimal, usamos

\[
 d_i\le U_i z_i,\qquad d_i\ge L_i(1-z_i),\qquad
 \ell_i\ge d_i,\qquad \ell_i\le U_i z_i,\qquad
 \ell_i\le d_i-L_i(1-z_i),\qquad r_i=q_i-\ell_i.
\]

Se (z_i=0), essas relações dão (d_i\le0,\ell_i=0); se (z_i=1), dão (d_i\ge0,\ell_i=d_i). No empate (d_i=0), ambos os valores binários são válidos. Para os três poços com expressão vazia, (r_i=q_i) e o regime reportado é zero. Os `deficit_bounds` servem **somente** para constantes Big-M válidas. Os `realized_bounds` não aparecem como restrições.

## Funções e restrição epsilon

Com os coeficientes públicos de `layer2`, impomos como expressões lineares

\[
FOPT=c_0+\sum_i c_i a_i+c_{Z2}\,\operatorname{PWL}_{Z2}(Z),
\qquad FWIT=w_0+w_ZZ.
\]

Maximizamos (FOPT) sujeito a (FWIT\le\texttt{epsilon_FWIT}). WBHP é apenas validação física externa segundo a instância e não integra este MILP. Não há outras restrições sobre (q_i,d_i,r_i).

## Execução e evidência

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R` (soma das vazões realizadas), `FOPT`, `FWIT` e `solver_gap`. Para soluções, `regimes` associa cada poço ao binário do ramo positivo do déficit; o valor zero é convencional para os três déficits identicamente nulos. Para inviabilidade ou erro, os campos numéricos sem solução são `null` e o estado é preservado como resultado experimental. O programa recalcula déficits, recortes, interpolações, FOPT e FWIT independentemente da matriz MILP e assinala discrepâncias. `evidence.json` registra os cinco valores epsilon públicos e o hash da fonte.
