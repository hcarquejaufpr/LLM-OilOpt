# Formulação MILP exata do problema público P2

## Dados, domínio e objetivo

Os dados são lidos de `shared/problema_p2_public.json`. Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. Impõe-se (q_1=79{,}5), os intervalos públicos de (q_2,ldots,q_8), e (sum_iq_i\le636). Defina

\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_ir_i,\quad Z=(R-600)/20,\quad a_i=(r_i-80)/20.
\]

Os déficits são exatamente as expressões `layer1_deficit_models`: intercepto, coeficientes lineares de (o_i,Q), e, para INJECT3, os termos `own2` e `Q2` avaliados pelas funções lineares por partes públicas. Modelos vazios têm déficit zero. A relação física especificada é (r_i=q_i-\operatorname{clip}(d_i,0,q_i)).

Com os coeficientes públicos, as funções de saída são

\[
\mathrm{FOPT}=\beta_0+\sum_{i=1}^8\beta_i a_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\qquad
\mathrm{FWIT}=\gamma_0+\gamma_Z Z.
\]

Maximiza-se FOPT sujeito a \(\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}\). Os coeficientes são lidos sem arredondamento adicional do JSON público. `model.json` apresenta a matriz linear concreta, com o limite superior da linha de FWIT representado pelo parâmetro `epsilon_FWIT`.

## Grafo exato de cada interpolação

Para uma função pública com nós \((x_j,v_j)\), (j=0,\ldots,n), cada segmento (j<n) recebe (b_j\in\{0,1\}) e (0\le t_j\le b_j). As equações são

\[
\sum_{j=0}^{n-1}b_j=1,\qquad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\qquad
v=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Isso representa a união exata dos segmentos fechados, inclusive os nós compartilhados. É aplicado separadamente a `own2_INJECT3`, `Q2` e `Z2`. Não há avaliação quadrática nem extrapolação. Os extremos dos nós cobrem os argumentos admissíveis do modelo público; a representação do grafo não retira pontos da região viável.

## Clipping exato

Os `deficit_bounds` públicos são limites auxiliares válidos, usados somente para obter constantes Big-M. Para cada déficit não nulo, seu limite superior (U_i) é menor que o limite inferior público de (q_i). Logo, sobre **toda** a região admissível, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\). Essa redução algébrica preserva também os casos de igualdade.

Seja (c_i=\max(d_i,0)), (y_i\in\{0,1\}), e sejam (L_i,U_i) os limites auxiliares arredondados para fora em (10^{-7}). A formulação é

\[
c_i\ge d_i,\quad c_i\ge0,\quad
c_i\le d_i-L_i(1-y_i),\quad c_i\le U_i y_i,\quad
r_i=q_i-c_i.
\]

Para déficit zero, (d_i=0) e (r_i=q_i). Os limites auxiliares de déficit e vazão realizada não são inseridos como restrições explícitas. Os Big-M são válidos pela garantia pública dos limites; portanto, não cortam nenhum ponto factível.

## Extensão experimental

Para (i\in\{6,7,8\}), seja (h_i\in\{0,1\}), (T=90), e ‎\([l_i,u_i]\) o domínio original. As restrições são

\[
q_i\le T+(u_i-T)h_i,\qquad
q_i\ge l_i+(T-l_i)h_i,\qquad
\sum_{i=6}^8h_i\le2,\qquad
q_6+q_7+q_8\le300.
\]

Assim (h_i=0) permite (q_i\le90), (h_i=1) permite (q_i\ge90), e ambas as escolhas são válidas em (q_i=90). Os domínios originais permanecem. Esta extensão consta do arquivo público, por isso é aplicada em todas as execuções e reportada em `regimes`.

## Implementação e saída

`solve.py` monta a matriz esparsa e chama `scipy.optimize.milp` (HiGHS), com tolerância relativa solicitada de (10^{-9}). A função objetivo omite apenas uma constante e é escalada por 1000, operações que preservam todos os ótimos. A linha de FWIT usa seus coeficientes lineares sem aproximação funcional. Os valores reportados de FOPT e FWIT são reavaliados nas funções públicas no ponto encontrado; `solver_gap` é o gap relativo retornado pelo solver para a função objetivo escalada.

Uso: `python3 solve.py --epsilon VALUE --output FILE`. Para solução encontrada, a saída contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e `regimes`. Em caso de inviabilidade ou erro do solver sem solução, os campos numéricos de solução são `null` e `status` registra o resultado. WBHP e `realized_bounds` não são restrições do modelo.
