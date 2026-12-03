# Formulação MILP exata do problema público P2

Esta formulação usa exclusivamente `shared/problema_p2_public.json`. O parâmetro de entrada é `epsilon_FWIT`. A extensão experimental de regimes descrita nesse arquivo faz parte do modelo implementado.

## Variáveis e domínio original

Para cada poço $i$, $q_i$ é a vazão solicitada e $r_i$ a realizada. Fixa-se $q_1=79.5$; para $i=2,\ldots,8$, $q_i$ pertence ao intervalo fechado publicado. Impõe-se a capacidade solicitada original $\sum_i q_i\le636$. Definem-se

\[
Q=(\sum_iq_i-600)/20,\quad o_3=(q_3-80)/20,\quad
Z=(\sum_ir_i-600)/20.
\]

Os déficits $d_i$ são exatamente as expressões de `layer1_deficit_models`, com `own=(q_i-80)/20`, `Q` como acima, e os termos `own2` e `Q2` dados pelas interpolações lineares públicas. Coeficientes ausentes valem zero. Assim, por exemplo,

\[
d_3=a_3+b_{o,3}o_3+b_{Q,3}Q+b_{o2,3}\operatorname{PWL}_{own2}(o_3)+b_{Q2,3}\operatorname{PWL}_{Q2}(Q).
\]

Para cada função PWL, sejam $x_j,v_j$ os nós e valores consecutivos publicados, $j=0,\ldots,m$. Introduzem-se $z_j\in\{0,1\}$ e $t_j\in[0,1]$, $j=0,\ldots,m-1$, com

\[
\sum_j z_j=1,\qquad 0\le t_j\le z_j,\qquad
x=\sum_j[x_jz_j+(x_{j+1}-x_j)t_j],\qquad
v=\sum_j[v_jz_j+(v_{j+1}-v_j)t_j].
\]

Isto representa exatamente o gráfico interpolado, incluindo os nós compartilhados, sem extrapolação. A construção é aplicada a `own2_INJECT3`, `Q2` e `Z2`. Os intervalos de nós cobrem os argumentos alcançáveis pelos domínios e limites auxiliares publicados; não há aproximação quadrática.

## Corte exato do déficit

Defina $c_i=\operatorname{clip}(d_i,0,q_i)$ e $r_i=q_i-c_i$. Para cada poço, há binárias $b_i^0,b_i^1,b_i^2$ com soma 1. Os três ramos são, respectivamente,

\[
(d_i\le0,\ c_i=0),\qquad
(0\le d_i\le q_i,\ c_i=d_i),\qquad
(d_i\ge q_i,\ c_i=q_i).
\]

As desigualdades Big-M em `model.json` ativam exatamente esses ramos. Escrevendo $L_i,U_i$ para `deficit_bounds`, $\underline q_i,\overline q_i$ para o domínio de $q_i$, $M_+=\max(1,U_i)$, $M_-=\max(1,-L_i)$ e $M_{dq}=\max(1,U_i-\underline q_i)$, elas são:

\[
\begin{aligned}
&0\le c_i\le q_i,\quad d_i\le M_+(1-b_i^0),\quad c_i\le\overline q_i(1-b_i^0),\\
&d_i\ge -M_-(1-b_i^1),\quad d_i-q_i\le M_{dq}(1-b_i^1),\\
&c_i-d_i\le(\overline q_i-L_i)(1-b_i^1),\quad d_i-c_i\le M_+(1-b_i^1),\\
&q_i-d_i\le(\overline q_i-L_i)(1-b_i^2),\quad q_i-c_i\le\overline q_i(1-b_i^2).
\end{aligned}
\]

`deficit_bounds` entra apenas nos valores de M. Não se acrescenta $L_i\le d_i\le U_i$. `realized_bounds` não é imposto como restrição. Mesmo quando os limites publicados implicam que o terceiro ramo não pode ocorrer, ele permanece explicitamente no modelo para preservar a definição completa de `clip`.

## Funções objetivo e restrições restantes

Com $\rho_i=(r_i-80)/20$ e $v_{Z2}=\operatorname{PWL}_{Z2}(Z)$, maximiza-se

\[
FOPT=a_F+\sum_{i=1}^8\beta_i\rho_i+\beta_{Z2}v_{Z2},
\]

com todos os coeficientes públicos. Impõe-se $FWIT=a_W+\beta_W Z\le\epsilon_{FWIT}$. O modelo não contém restrição de WBHP.

A extensão experimental introduz $y_i\in\{0,1\}$ para $i\in\{6,7,8\}$. Usando os limites originais $\underline q_i,\overline q_i$:

\[
q_i\le90+(\overline q_i-90)y_i,\qquad
q_i\ge\underline q_i+(90-\underline q_i)y_i,\qquad
\sum_{i=6}^8q_i\le300,\qquad
\sum_{i=6}^8y_i\le2.
\]

Ambos os valores de $y_i$ são válidos quando $q_i=90$, exatamente como especificado.

## Implementação e verificação

`solve.py` monta a matriz MILP e chama SciPy/HiGHS. A interface é `python3 solve.py --epsilon VALUE --output FILE`. A saída JSON contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e `regimes`. Para soluções ótimas, `realized`, `FOPT` e `FWIT` são recalculados diretamente das funções públicas e das interpolações, independentemente dos valores das variáveis auxiliares do MILP. Em resultados inviáveis ou com erro, os campos de solução são nulos e o status identifica o resultado. `model.json` é a instância linearizada auditável para P4; sua linha `FWIT_at_most_epsilon` é reconstruída para qualquer epsilon informado à interface.
