# Formulação MILP exata do problema público P2

Fonte única: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). O programa `solve.py` implementa esta formulação com SciPy/HiGHS. Todos os coeficientes e nós são lidos do JSON público, sem aproximação quadrática.

## Variáveis e funções

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) é a realizada. (q_1=79.5); os demais (q_i) respeitam os domínios publicados. Defina

\[
Q=(\sum_iq_i-600)/20,\quad o_3=(q_3-80)/20,\quad R=\sum_i r_i,\quad Z=(R-600)/20.
\]

As três funções tabuladas (g_{o^2}(o_3)), (g_{Q^2}(Q)) e (g_{Z^2}(Z)) são interpoladas linearmente entre nós consecutivos, sem extrapolação. Para qualquer tabela ((a_j,v_j)_{j=0}^{n}), introduza, para cada segmento (j=0,\ldots,n-1), (s_j\in\{0,1\}) e (0\le t_j\le s_j). Impõem-se

\[
\sum_j s_j=1,\qquad x=\sum_j[a_js_j+(a_{j+1}-a_j)t_j],\qquad
 g(x)=\sum_j[v_js_j+(v_{j+1}-v_j)t_j].
\]

Isso representa exatamente o gráfico da interpolação publicada, inclusive os nós compartilhados entre segmentos.

Os déficits são exatamente os modelos `layer1_deficit_models`, com `own2` e `Q2` substituídos pelos valores das respectivas interpolações. Para (i\in\{1,3,6,7,8\}), seja (d_i) esse déficit e (w_i=\max(d_i,0)). Com (L_i,U_i) obtidos de `deficit_bounds` e binária (b_i), a linearização é

\[
 w_i\ge0,\quad w_i\ge d_i,\quad w_i\le U_i b_i,\quad
 w_i\le d_i-L_i(1-b_i),\quad r_i=q_i-w_i.
\]

Cada (L_i\le d_i\le U_i) é um limite válido derivado do conjunto viável original; os valores **não** são impostos como restrições adicionais. Em todos esses poços, (U_i<\min q_i), portanto o corte superior de `clip(d_i,0,q_i)` nunca atua e (w_i=\operatorname{clip}(d_i,0,q_i)). Nos poços 2, 4 e 5, (d_i=0) e (r_i=q_i). `realized_bounds` também não gera restrições.

Os indicadores publicados são

\[
\mathrm{FOPT}=\alpha_F+\sum_{i=1}^{8}\beta_i(r_i-80)/20+\beta_{Z^2}g_{Z^2}(Z),
\qquad \mathrm{FWIT}=\alpha_W+\beta_Z Z.
\]

Maximiza-se FOPT sujeito a (\sum_iq_i\le636) e (\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}), além das definições acima.

## Extensão experimental pública

Para (i\in\{6,7,8\}), a binária (y_i) indica o regime alto. Com domínio original ([\ell_i,u_i]) e limite (T=90):

\[
q_i\le T+(u_i-T)y_i,\qquad q_i\ge\ell_i+(T-\ell_i)y_i,
\qquad\sum_{i=6}^{8}y_i\le2,\qquad\sum_{i=6}^{8}q_i\le300.
\]

Em (q_i=90), ambos os valores de (y_i) são permitidos. Estes são exatamente os limites da extensão experimental pública. WBHP é apenas validação externa e não entra no MILP.

## Interface e precisão

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e `regimes` quando a extensão está presente. O objetivo é escalado por (10^5) e a restrição FWIT pelo mesmo fator para estabilidade numérica; isso não altera o modelo matemático. `solver_gap` é o gap relativo informado pelo HiGHS. As saídas são recalculadas pelas funções publicadas a partir de `requested`. Como todo MILP computacional, os resultados numéricos obedecem às tolerâncias de ponto flutuante do solver.
