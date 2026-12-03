# Formulação MILP do problema P2 público

Fonte única: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). Esta formulação inclui a extensão experimental presente nesse arquivo. O programa lê o JSON público em cada execução; `model.json` registra a matriz e os limites construídos a partir dele. A formulação é exata para a interpolação linear tabulada, dentro da precisão numérica do solver.

## Variáveis e funções

Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit e (r_i) a vazão realizada. (q_1=79{,}5); os demais (q_i) têm exatamente os domínios públicos. Defina

\[
Q=(\sum_i q_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_i r_i,\quad Z=(R-600)/20,\quad a_i=(r_i-80)/20.
\]

Cada função tabulada `own2_INJECT3`, `Q2` e `Z2` é representada como a união exata dos seus segmentos fechados. Para nós \((x_j,v_j)\), introduza uma binária (b_j) e uma fração contínua (t_j) por segmento:

\[
\sum_j b_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
f=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Isso reproduz a interpolação linear entre nós consecutivos, inclusive os nós compartilhados. Os argumentos não extrapolam os nós públicos: (Q) resulta dos domínios e da capacidade solicitada; (o_3) resulta do domínio de (q_3); (Z) resulta dos limites públicos válidos de (r_i), usados aqui apenas para validar a cobertura dos nós. Nenhuma função PWL é substituída por um quadrado analítico.

Os déficits seguem exatamente os coeficientes de `layer1_deficit_models`: (d_i=\beta_{0i}+\beta_{Qi}Q+\beta_{oi}o_i+\beta_{o2i}\operatorname{PWL}_{o3}(o_3)+\beta_{Q2i}\operatorname{PWL}_{Q2}(Q)), com coeficientes ausentes iguais a zero. O objetivo e a métrica de água seguem `layer2`:

\[
FOPT=\beta_0+\sum_i\beta_i a_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\qquad FWIT=\gamma_0+\gamma_Z Z.
\]

## Saturação exata do déficit

Para os poços com déficit não nulo, os limites auxiliares públicos satisfazem (L_i\le d_i\le U_i<\min q_i), com (L_i\le0\le U_i). Portanto, em todo o conjunto viável original, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). Introduza (c_i) e (z_i\in\{0,1\}):

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le U_i z_i,\quad c_i\le d_i-L_i(1-z_i),\quad
r_i=q_i-c_i.
\]

Quando (z_i=0), as inequações impõem (c_i=0,d_i\le0); quando (z_i=1), impõem (c_i=d_i\ge0). Para os déficits identicamente zero, (r_i=q_i). Os limites `deficit_bounds` são usados somente como constantes Big-M válidas; não há linhas adicionais (L_i\le d_i\le U_i). Os `realized_bounds` não são impostos como restrições.

## Restrições públicas e extensão experimental

\[
\sum_iq_i\le636,\qquad FWIT\le\epsilon_{FWIT}.
\]

Para (i\in\{6,7,8\}), a extensão pública introduz (y_i\in\{0,1\}), limiar (T=90), limites de domínio (l_i,u_i), e impõe

\[
q_i\le T+(u_i-T)y_i,\qquad
q_i\ge l_i+(T-l_i)y_i,\qquad
\sum_{i=6}^8y_i\le2,\qquad
\sum_{i=6}^8q_i\le300.
\]

Em (q_i=90), ambos os valores de (y_i) são admitidos. Essas são as únicas restrições adicionais, e são parte explícita da extensão experimental pública. WBHP é validação externa e não entra no MILP.

## Solução e saída

Maximiza-se `FOPT` com `scipy.optimize.milp` (HiGHS), tolerância relativa de gap solicitada de `1e-9`. Execute `python3 solve.py --epsilon VALUE --output FILE`. O resultado inclui as vazões solicitadas e realizadas, `R`, `FOPT`, `FWIT`, `solver_gap` e `regimes`. O código recalcula as funções tabuladas, déficits, métricas e restrições a partir da solução e registra o resultado em `verification`. `solver_gap` é o gap reportado pelo solver; um valor zero certifica o MILP formulado conforme as tolerâncias numéricas, não um ótimo físico global.
