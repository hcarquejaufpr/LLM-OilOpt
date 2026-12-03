# Formulação MILP pública P2

Fonte única dos dados: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). `solve.py` lê esse arquivo a cada execução. O problema é maximizar FOPT sob o parâmetro fornecido `epsilon_FWIT`.

## Variáveis e restrições de decisão

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. Impõe-se (q_1=79.5), os intervalos públicos para (q_2,\ldots,q_8), e (\sum_i q_i\le636). Definimos (Q=(\sum_iq_i-600)/20), (a_i=(q_i-80)/20), (R=\sum_i r_i), e (Z=(R-600)/20). As variáveis auxiliares apenas representam funções; não há restrição de WBHP nem restrições separadas de `deficit_bounds` ou `realized_bounds`.

Na extensão experimental, para (i\in\{6,7,8\}), (y_i\in\{0,1\}). Com limites públicos (l_i,u_i), o modelo impõe

\[
q_i\le90+(u_i-90)y_i,\qquad q_i\ge l_i+(90-l_i)y_i,
\qquad\sum_{i=6}^8y_i\le2,\qquad\sum_{i=6}^8q_i\le300.
\]

Assim, (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90); ambas as escolhas são possíveis em (q_i=90).

## Interpolação linear exata

Para cada tabela pública (P\in\{\text{own2_INJECT3},Q2,Z2\}), com nós ((x_j,v_j)), cada segmento (j=0,\ldots,n-2) tem binária (s_j) e fração (0\le t_j\le s_j). As igualdades

\[
\sum_j s_j=1,\quad x=\sum_j[x_js_j+(x_{j+1}-x_j)t_j],\quad
P(x)=\sum_j[v_js_j+(v_{j+1}-v_j)t_j]
\]

selecionam exatamente um segmento e interpolam linearmente entre seus nós. Nenhuma função quadrática substitui as tabelas. O domínio da própria função é o intervalo de nós, sem extrapolação. Os extremos da entrada são cobertos pelos limites públicos: (Q\in[-8.95,1.8]); os limites de `realized_bounds` dão (Z\in[-10.085089006202,1.8]), até arredondamento dos nós.

## Déficit e realização

Cada déficit (d_i) usa literalmente os coeficientes em `layer1_deficit_models`, com intercepto e termos ausentes tratados como zero. Em particular,

\[
d_3=c_0+c_a a_3+c_Q Q+c_{a2}P_{\mathrm{own2}}(a_3)+c_{Q2}P_{Q2}(Q).
\]

Os outros déficits usam apenas os termos indicados no JSON. Para déficit não nulo, seja (t_i=\max(0,d_i)), com binária (b_i). Usam-se os valores públicos `deficit_bounds` (L_i,U_i), ampliados para fora em (10^{-7}) devido à representação decimal, **somente como constantes Big-M**:

\[
t_i\ge0,\quad t_i\ge d_i,\quad t_i\le U_i b_i,\quad
t_i\le d_i-L_i(1-b_i).
\]

Essas quatro desigualdades dão exatamente (t_i=\max(0,d_i)). Para todos os poços, (U_i<\min q_i) (o maior (U_i) é aproximadamente 5.89 e o menor (q_i) é 34.5). Portanto (\operatorname{clip}(d_i,0,q_i)=t_i) em todo o domínio público; (r_i=q_i-t_i) implementa a definição completa de realização. Para os modelos vazios, (d_i=0) e (r_i=q_i). Os limites auxiliares não são adicionados como linhas de viabilidade independentes.

## Funções de saída e objetivo

Com os coeficientes do JSON,

\[
FOPT=c_F+\sum_{i=1}^8\beta_i(r_i-80)/20+\beta_{Z2}P_{Z2}(Z),
\qquad FWIT=c_W+\beta_Z Z.
\]

O MILP impõe (FWIT\le\epsilon_{FWIT}) e maximiza (FOPT). O HiGHS, chamado por `scipy.optimize.milp`, resolve o problema inteiro misto. `solver_gap` é o gap relativo MIP informado pelo resolvedor. A saída inclui os (y_i) quando há extensão experimental. Uma instância inviável produz status `infeasible`, mensagem diagnóstica e código de saída 2; não se fabrica uma solução numérica para ela.
