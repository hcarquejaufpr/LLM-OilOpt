# Formulação MILP exata do problema P2 público

O arquivo `shared/problema_p2_public.json` é a fonte de todos os coeficientes,
limites de decisão e nós de interpolação. O parâmetro da execução é
\(\epsilon_{FWIT}\). O modelo maximiza \(FOPT\) e usa somente as restrições
descritas nesse arquivo.

## Variáveis de decisão e funções públicas

Para os oito poços, \(q_1=79.5\), e \(q_i\) pertence ao respectivo intervalo
`decision_variables.domains` para \(i=2,\ldots,8\). Impõe-se
\(\sum_i q_i\le636\). As variáveis normalizadas são

\[
Q=(\sum_i q_i-600)/20,\quad o_3=(q_3-80)/20,\quad
Z=(\sum_i r_i-600)/20,\quad u_i=(r_i-80)/20.
\]

Os déficits são exatamente os modelos `layer1_deficit_models`. Coeficientes
ausentes valem zero. Para `INJECT3`, os termos `own2` e `Q2` multiplicam,
respectivamente, os valores interpolados das tabelas públicas
`own2_INJECT3` em \(o_3\) e `Q2` em \(Q\). Assim,

\[
d_i=\alpha_i+\beta_i^{own}(q_i-80)/20+\beta_i^Q Q
 +\mathbf1_{i=3}(\beta_3^{own2}P_{own2}(o_3)
 +\beta_3^{Q2}P_{Q2}(Q)).
\]

A realização é \(r_i=q_i-\operatorname{clip}(d_i,0,q_i)\). O limite superior
público de cada déficit não nulo é estritamente menor que o limite inferior
do \(q_i\) correspondente. Portanto \(d_i<q_i\) em todo o domínio e
\(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\). Esta é uma simplificação
algébrica da função original, sem alteração do conjunto viável. Nos poços
com modelo vazio, \(d_i=0\) e \(r_i=q_i\).

Finalmente, usando os coeficientes públicos da segunda camada,

\[
FOPT=\alpha_F+\sum_{i=1}^8\beta_i^F u_i+\beta_{Z2}^F P_{Z2}(Z),
\qquad FWIT=\alpha_W+\beta_Z^W Z\le\epsilon_{FWIT}.
\]

## Grafos lineares por partes

Para cada uma das três tabelas \(P\), com pares consecutivos
\((x_j,y_j)\), criam-se \(a_j\in\{0,1\}\) e \(0\le t_j\le a_j\), um par por
segmento. As equações são

\[
\sum_j a_j=1,\quad
x=\sum_j[x_j a_j+(x_{j+1}-x_j)t_j],\quad
P(x)=\sum_j[y_j a_j+(y_{j+1}-y_j)t_j].
\]

Isso representa exatamente a interpolação linear entre nós consecutivos,
incluindo os próprios nós, sem extrapolação. Nenhum termo `own2`, `Q2` ou
`Z2` é substituído por quadrático.

## Grafo do clipping e Big M

Para cada déficit não nulo, usa-se \(s_i=\max(d_i,0)\) e uma binária
\(b_i\). Se \([L_i,U_i]\) é `deficit_bounds`, definem-se
\(M_i^-=\max(0,-L_i)+10^{-8}\) e
\(M_i^+=\max(0,U_i)+10^{-8}\). As restrições são

\[
s_i\ge0,\quad s_i\ge d_i,\quad s_i\le M_i^+b_i,\quad
s_i-d_i\le M_i^-(1-b_i),\quad r_i=q_i-s_i.
\]

Se \(b_i=0\), as equações dão \(s_i=0\) e \(d_i\le0\); se \(b_i=1\), dão
\(s_i=d_i\) e \(d_i\ge0\). Os limites `deficit_bounds` servem apenas para
calcular Big M; `realized_bounds` não são impostos. A validade dos limites
auxiliares é dada pelo arquivo público. A folga numérica \(10^{-8}\) evita
excluir pontos por arredondamento decimal dos limites fornecidos.

## Extensão experimental, quando presente

Se `experimental_extension` constar do arquivo público, o programa cria
\(y_i\in\{0,1\}\) para os poços indicados, com \(q_i\le T\) quando
\(y_i=0\) e \(q_i\ge T\) quando \(y_i=1\). Com \([l_i,h_i]\) do domínio:

\[
q_i-(h_i-T)y_i\le T,\qquad
q_i-(T-l_i)y_i\ge l_i.
\]

Também impõe \(\sum y_i\le\texttt{max_high_regimes}\) e
\(\sum_{i\in E}q_i\le\texttt{group_capacity}\). A saída inclui o mapa
`regimes`. Sem essa extensão, não há tais variáveis nem restrições.

## Execução e retorno

`python3 solve.py --epsilon VALUE --output FILE` monta e resolve o MILP com
SciPy/HiGHS. Retorna `status`, `epsilon_FWIT`, os mapas `requested` e
`realized`, `R`, `FOPT`, `FWIT` e `solver_gap`. As funções são reavaliadas
pelos nós públicos no ponto retornado. Se o problema for inviável, os campos
sem solução são `null`, e `status` é `infeasible`.
