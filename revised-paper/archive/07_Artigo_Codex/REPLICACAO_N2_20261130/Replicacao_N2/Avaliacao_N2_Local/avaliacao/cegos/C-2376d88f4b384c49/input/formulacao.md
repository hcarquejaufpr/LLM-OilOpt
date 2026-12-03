# Formulação MILP exata do problema P2 público v3

Fonte única: `shared/problema_p2_public.json`. O objetivo é maximizar FOPT para o parâmetro de entrada `epsilon_FWIT`. A extensão experimental presente nessa fonte integra este modelo. Seus regimes são restrições matemáticas experimentais, sem interpretação de validação física.

## Variáveis e funções

Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit do primeiro nível, (c_i=\operatorname{clip}(d_i,0,q_i)) e (r_i=q_i-c_i). As variáveis (q_i) respeitam os domínios públicos, com (q_1=79{,}5). Definem-se

\[
Q=(\sum_i q_i-600)/20,\quad o_i=(q_i-80)/20,\quad
Z=(\sum_i r_i-600)/20,\quad a_i=(r_i-80)/20.
\]

Para cada função tabulada (f\in\{\texttt{own2_INJECT3},\texttt{Q2},\texttt{Z2}\}), os nós consecutivos são ((x_s,v_s)). A formulação abaixo usa uma variável binária (b_s) e uma fração contínua (t_s) para cada segmento:

\[
\sum_s b_s=1,\quad 0\le t_s\le b_s,\quad
x=\sum_s[x_s b_s+(x_{s+1}-x_s)t_s],\quad
f(x)=\sum_s[v_s b_s+(v_{s+1}-v_s)t_s].
\]

Isso representa exatamente o gráfico da interpolação linear entre nós consecutivos. Não há extrapolação nem substituição por (x^2). Os valores tabulados são usados como publicados, inclusive seus arredondamentos.

Os déficits são exatamente as expressões de `layer1_deficit_models`, usando (o_3), (Q), `own2_INJECT3(o_3)` e `Q2(Q)` conforme os coeficientes de cada poço. Para os poços sem coeficientes, (d_i=0).

O maior limite superior público dos déficits é (5{,}889185), enquanto o menor limite inferior das vazões solicitadas é (34{,}5). Portanto, em todo ponto do conjunto viável original, (d_i<q_i), e a saturação superior do recorte nunca é ativada. A identidade **exata nesse conjunto** é (c_i=\max(d_i,0)). Para cada déficit que pode variar de sinal, a binária (z_i) impõe

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le d_i-L_i(1-z_i),\quad c_i\le U_i z_i,
\]

em que (L_i) e (U_i) derivam de `deficit_bounds`, arredondados para fora em (10^{-7}). Se (z_i=0), resulta (c_i=0) e (d_i\le0); se (z_i=1), resulta (c_i=d_i\ge0). Esses limites auxiliares não são impostos diretamente a (d_i), e `realized_bounds` não são impostos a (r_i). Para déficits identicamente nulos, (c_i=0).

As funções de segundo nível são exatamente

\[
\mathrm{FOPT}=\alpha_F+\sum_i\beta_i a_i+\beta_{Z2}\,\texttt{Z2}(Z),\qquad
\mathrm{FWIT}=\alpha_W+\beta_Z Z,
\]

com os coeficientes públicos. O problema maximiza FOPT sujeito a

\[
\sum_i q_i\le636,\qquad \mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}.
\]

## Extensão experimental pública

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}) indica regime alto. Seja ([l_i,u_i]) o domínio público de (q_i). As restrições são

\[
q_i\le90+(u_i-90)y_i,\qquad
q_i\ge l_i+(90-l_i)y_i,\qquad
\sum_{i=6}^{8}y_i\le2,\qquad
\sum_{i=6}^{8}q_i\le300.
\]

Assim, (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90); ambos são possíveis em (q_i=90). Todos os domínios originais permanecem vigentes.

## Execução e interpretação

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com o estado, valores solicitados e realizados, (R=\sum_i r_i), FOPT, FWIT, gap certificado pelo solver e `regimes`. As soluções são verificadas por avaliação independente das expressões públicas e da interpolação. `optimal` refere-se ao MILP formulado e à tolerância numérica do solver, não a um ótimo físico global. WBHP permanece fora do modelo, como validação física externa. Não foram usados dados reservados ou simulação física.
