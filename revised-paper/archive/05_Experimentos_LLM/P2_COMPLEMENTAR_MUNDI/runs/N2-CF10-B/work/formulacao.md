# Formulação MILP exata do problema P2 público

Fonte única dos dados: `shared/problema_p2_public.json` (schema `p2-public-problem-v3-semantic-closed`). Seja \(W=\{1,\ldots,8\}\), com variáveis contínuas \(q_i,r_i,d_i,c_i\). Os valores de \(q_1\) e os limites dos demais \(q_i\) são os publicados. Defina

\[
S=\sum_i q_i,\quad Q=(S-600)/20,\quad R=\sum_i r_i,\quad Z=(R-600)/20.
\]

Imponha \(S\le636\). Para qualquer tabela pública de interpolação \((x_j,v_j)\), \(j=0,\ldots,n\), represente seu gráfico usando \(b_j\in\{0,1\}\) e \(0\le t_j\le b_j\), \(j=0,\ldots,n-1\):

\[
\sum_j b_j=1,\qquad x=\sum_j[x_j b_j+(x_{j+1}-x_j)t_j],\qquad
v=\sum_j[v_j b_j+(v_{j+1}-v_j)t_j].
\]

Essa é exatamente a interpolação linear entre nós consecutivos, inclusive nos extremos; não há extrapolação. Aplique a `own2_INJECT3` no argumento \((q_3-80)/20\), a `Q2` em \(Q\), e a `Z2` em \(Z\). Os nomes `own2`, `Q2` e `Z2` designam os valores das tabelas, sem operação de quadrado adicional.

Para cada poço, \(d_i\) é a equação publicada em `layer1_deficit_models`, usando \(\mathrm{own}_i=(q_i-80)/20\), \(Q\) e, para INJECT3, os dois valores interpolados. Coeficientes ausentes valem zero. Os três modelos vazios têm \(d_i=0\) e \(r_i=q_i\).

Para os outros poços, \(y_i\in\{0,1\}\), \(c_i\ge0\), e

\[
c_i\ge d_i,\qquad c_i\le d_i+M_i^-(1-y_i),\qquad
c_i\le M_i^+ y_i,\qquad r_i=q_i-c_i.
\]

Os \(M_i^-\) e \(M_i^+\) são, respectivamente, \(\max(0,-L_i)+10^{-7}\) e \(\max(0,U_i)+10^{-7}\), onde \([L_i,U_i]\) são os limites auxiliares publicados para \(d_i\). Essas desigualdades forçam \(c_i=\max(d_i,0)\). Para todos os poços com déficit não nulo, o limite superior publicado \(U_i\) é estritamente menor que o limite inferior permitido de \(q_i\). Portanto \(d_i<q_i\) em todo o domínio público e \(c_i=\operatorname{clip}(d_i,0,q_i)\). Os limites auxiliares de déficit e de vazão realizada são usados apenas nessa justificativa; não são impostos como restrições separadas. A margem \(10^{-7}\) amplia os Big-M para acomodar o arredondamento decimal dos limites fornecidos.

Com os coeficientes publicados, imponha

\[
\mathrm{FWIT}=a_W+b_W Z\le\epsilon_{\mathrm{FWIT}},
\]

representado diretamente pela linha \(b_W Z\le\epsilon_{\mathrm{FWIT}}-a_W\). Maximize

\[
\mathrm{FOPT}=a_F+\sum_{i=1}^8\beta_i(r_i-80)/20+\beta_{Z2}\operatorname{PWL}_{Z2}(Z).
\]

A constante \(a_F-4\sum_i\beta_i\) não afeta o otimizador e é recuperada ao calcular a saída. A função objetivo usa os valores interpolados exatos da tabela, nunca uma função quadrática.

## Extensão experimental

Como `experimental_extension` está presente no arquivo público, para \(i\in\{6,7,8\}\) inclua \(h_i\in\{0,1\}\), onde \(h_i=0\) permite \(q_i\le90\) e \(h_i=1\) permite \(q_i\ge90\). Usando os limites originais \(\ell_i,u_i\):

\[
q_i\le90+(u_i-90)h_i,\qquad q_i\ge\ell_i+(90-\ell_i)h_i,
\qquad \sum_i h_i\le2,\quad q_6+q_7+q_8\le300.
\]

Na igualdade \(q_i=90\), ambos os valores binários são admissíveis. A saída `regimes` fornece os valores escolhidos. Não se adiciona WBHP nem qualquer outra restrição.

## Implementação

`solve.py` lê o JSON público no diretório do projeto, constrói essas linhas com `scipy.optimize.milp`/HiGHS e recebe `--epsilon VALUE --output FILE`. `model.json` é uma exportação explícita das variáveis, coeficientes e linhas para o valor de referência P4; `FWIT_epsilon.upper` é reconstruído em cada execução como `epsilon_FWIT - 2159936.0100392425`. `FOPT`, `FWIT` e `R` da saída são recalculados pelas funções públicas no ponto encontrado. `solver_gap` é o limite relativo de gap informado pelo HiGHS.
