# Formulação MILP do problema P2 público

Fonte: `shared/problema_p2_public.json` (schema `p2-public-problem-v3-semantic-closed`). A implementação está em `solve.py`. Esta formulação representa exatamente as funções lineares por partes especificadas; a solução numérica está sujeita às tolerâncias do HiGHS.

## Variáveis e conjunto viável

Para cada poço (i=1,\ldots,8), (q_i) é a vazão solicitada, (d_i) o déficit e (r_i) a vazão realizada. (q_1=79.5); os demais (q_i) obedecem aos intervalos `decision_variables.domains`. Impõe-se (\sum_i q_i\le636). Definem-se

\[
Q=(\sum_i q_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_i r_i,\quad Z=(R-600)/20,\quad u_i=(r_i-80)/20.
\]

O déficit (d_i) é a combinação afim dos coeficientes públicos `layer1_deficit_models`. Para INJECT3, os termos `own2` e `Q2` são as interpolações lineares dos respectivos nós públicos avaliadas em (o_3) e (Q). Coeficientes ausentes valem zero. A relação solicitada–realizada é (r_i=q_i-\min\{\max\{d_i,0\},q_i\}).

O objetivo é maximizar

\[
FOPT=\beta_0+\sum_{i=1}^8\beta_i u_i+\beta_{Z2}P_{Z2}(Z),
\]

com os coeficientes de `layer2.FOPT`. A restrição paramétrica é (FWIT=\gamma_0+\gamma_Z Z\le\epsilon_{FWIT}), com os coeficientes de `layer2.FWIT`.

## Grafo exato de cada interpolação

Para nós consecutivos ((x_j,v_j)) e ((x_{j+1},v_{j+1})), criam-se (b_j\in\{0,1\}) e (t_j\in[0,1]). A formulação é

\[
\sum_j b_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
P(x)=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Ela escolhe um único segmento fechado e interpola nele, sem extrapolação. É usada para `own2_INJECT3`, `Q2` e `Z2`. Os valores tabulados são usados literalmente; nenhuma função quadrática os substitui.

## Recorte exato do déficit

Sejam (c_i=\max(d_i,0)), (h_i=\min(c_i,q_i)) e (r_i=q_i-h_i). Os limites públicos (L_i^d,U_i^d) de déficit servem **somente** para calcular constantes válidas: (M_i^-=\max(0,-L_i^d)), (U_i^c=\max(0,U_i^d)), (M_i^{cq}=\max(0,U_i^c-L_i^q)) e (M_i^{qc}=U_i^q). Os limites de déficit e de vazão realizada não são impostos como restrições adicionais.

Com binária (b_i), o primeiro máximo é representado por

\[
c_i\ge d_i,\quad c_i\ge0,\quad
c_i\le d_i+M_i^-(1-b_i),\quad c_i\le U_i^c b_i.
\]

Com binária (a_i), o mínimo é representado por

\[
h_i\le c_i,\quad h_i\le q_i,\quad
h_i\ge c_i-M_i^{cq}(1-a_i),\quad
h_i\ge q_i-M_i^{qc}a_i.
\]

Os limites auxiliares (0\le c_i,h_i\le U_i^c) decorrem dessas definições e dos limites válidos usados para Big-M.

## Extensão experimental pública

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}). Se (y_i=0), (q_i\le90); se (y_i=1), (q_i\ge90). As desigualdades lineares implementadas são (q_i\le90+(U_i^q-90)y_i) e (q_i\ge L_i^q+(90-L_i^q)y_i). Ambas as escolhas são permitidas em (q_i=90). Também se impõem (\sum_{i=6}^8 y_i\le2) e (q_6+q_7+q_8\le300). Esses limites vêm de `experimental_extension` e preservam os domínios originais.

## Interface e solução

`python3 solve.py --epsilon VALUE --output FILE` resolve o MILP com `scipy.optimize.milp` (HiGHS) e grava status, epsilon, vazões, (R), FOPT, FWIT, gap e regimes. Uma solução é emitida apenas quando o solver retorna status ótimo; inviabilidade ou falha produz erro de processo. `solver_gap` é o gap relativo reportado pelo solver, não uma afirmação de ótimo físico do reservatório. WBHP permanece exclusivamente em validação externa e não aparece no MILP.
