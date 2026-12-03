# Formulação MILP exata do problema P2 público

Fonte única de parâmetros: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). O parâmetro de execução é `epsilon_FWIT`. O objetivo é maximizar `FOPT`.

## Variáveis e restrições físicas públicas

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. Impõem-se somente (q_1=79.5), os intervalos públicos de (q_2,\ldots,q_8), (\sum_i q_i\le636), e (FWIT\le\epsilon_{FWIT}). Define-se (R=\sum_i r_i), (Q=(\sum_i q_i-600)/20), (Z=(R-600)/20), `own_i=(q_i-80)/20` e `real_i=(r_i-80)/20`. `WBHP` não participa do modelo.

Para as tabelas públicas `own2_INJECT3`, `Q2` e `Z2`, (P(x)) é a interpolação **linear** entre nós consecutivos, com os valores da tabela, sem extrapolação. A tabela `own2_INJECT3` recebe `own_3`; `Q2` recebe (Q); `Z2` recebe (Z). Em particular, as tabelas não são substituídas por quadráticas.

O déficit de cada poço é exatamente a combinação indicada em `layer1_deficit_models`: intercepto mais os coeficientes de `own_i`, (Q), (P_{own2}(own_3)) e (P_{Q2}(Q)) que constarem para o poço. Modelos vazios têm déficit zero. Os valores das variáveis são ligados por (r_i=q_i-\operatorname{clip}(d_i,0,q_i)).

## Grafo MILP de cada interpolação

Para nós ((x_j,y_j)), (j=0,\ldots,n), introduzem-se binárias (b_j) e contínuas (t_j), (j=0,\ldots,n-1), com

\[
\sum_j b_j=1,\qquad 0\le t_j\le b_j,
\]
\[
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
P(x)=\sum_j[y_jb_j+(y_{j+1}-y_j)t_j].
\]

Assim, exatamente um segmento fechado é escolhido; nos nós comuns, qualquer um dos dois segmentos adjacentes fornece o mesmo valor. O intervalo dos nós cobre todos os argumentos alcançáveis sob as restrições públicas. A seleção do segmento, portanto, não corta pontos factíveis.

## Grafo MILP do `clip`

Para os cinco poços com modelo de déficit não vazio, os intervalos públicos auxiliares (L_i\le d_i\le U_i) satisfazem (U_i<\min q_i). Logo, sobre **todo** o domínio factível, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). Introduzem-se (c_i) contínua e (a_i\in\{0,1\}), com

\[
c_i\ge d_i,\quad c_i\ge0,\quad
c_i\le d_i-L_i(1-a_i),\quad c_i\le U_i a_i,\quad
r_i=q_i-c_i.
\]

Se (a_i=0), resulta (c_i=0,d_i\le0). Se (a_i=1), resulta (c_i=d_i,d_i\ge0). Para os outros três poços, (r_i=q_i). (L_i,U_i) são usados **somente** como constantes Big-M; não há limites adicionais sobre (d_i) ou (r_i). A saída `regimes` informa (a_i) e usa zero nos três poços sem déficit.

## Funções finais e objetivo

Com os coeficientes públicos,

\[
FOPT=\beta_0+\sum_{i=1}^{8}\beta_i(r_i-80)/20+\beta_{Z2}P_{Z2}(Z),
\]
\[
FWIT=\gamma_0+\gamma_Z Z.
\]

O MILP maximiza (FOPT) sujeito a (FWIT\le\epsilon_{FWIT}). Nenhuma restrição de déficit, vazão realizada ou WBHP foi acrescentada. As igualdades auxiliares e as restrições disjuntivas acima representam os gráficos das funções públicas e, por isso, preservam o conjunto factível original projetado em (q,r).

## Implementação

`python3 solve.py --epsilon VALUE --output FILE` lê somente o JSON público e resolve via SciPy/HiGHS. O arquivo de saída contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, quando há solução, `regimes`. Os valores de saída são recalculados diretamente pelas fórmulas públicas após a solução; discrepância maior que `1e-4` recebe status `error`. Status `infeasible`, `limit` e `error` também são resultados experimentais, sem fabricar uma solução. `solver_gap` é a lacuna MIP reportada pelo solver (sujeita a aritmética de ponto flutuante).
