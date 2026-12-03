# Formulação MILP exata para P2 público

## Dados e variáveis

Os dados numéricos são lidos de `shared/problema_p2_public.json`. Seja (W) o conjunto dos oito poços. (q_i) é a vazão solicitada, (d_i) o déficit, (c_i) o déficit recortado, (r_i=q_i-c_i) a vazão realizada e (R=\sum_i r_i). A variável (q_1=79.5); para (i=2,\ldots,8), (q_i) pertence exatamente ao intervalo público correspondente. Impõe-se apenas (\sum_i q_i\le636) como restrição de capacidade solicitada.

Definem-se (Q=(\sum_iq_i-600)/20), (u_i=(q_i-80)/20), (Z=(R-600)/20) e (v_i=(r_i-80)/20). Os déficits são as expressões afins de `layer1_deficit_models`; para INJECT3, os termos `own2` e `Q2` são, respectivamente, as interpolações lineares tabeladas de (u_3) e (Q). Coeficientes ausentes valem zero.

## Interpolação linear exata

Para cada tabela com nós ((x_j,y_j)), (j=0,\ldots,n), introduzem-se binárias (b_j) e contínuas (t_j), (j=0,\ldots,n-1):

\[
\sum_jb_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
y=\sum_j[y_jb_j+(y_{j+1}-y_j)t_j].
\]

A binária seleciona exatamente um segmento; (t_j) percorre esse segmento. Assim, (y) pertence exatamente ao gráfico interpolado, incluindo nós compartilhados, sem extrapolação. Essa construção é usada separadamente para `own2_INJECT3`, `Q2` e `Z2`. Os nomes `own2`, `Q2` e `Z2` designam as tabelas; seus valores **não** são substituídos por quadrados analíticos.

## Recorte exato

O problema público define (c_i=\operatorname{clip}(d_i,0,q_i)). Cada limite superior público de déficit é estritamente menor que o limite inferior da respectiva (q_i). Logo, em todo ponto do domínio público, (d_i<q_i), e a identidade exata é (c_i=\max(d_i,0)). Isso elimina somente um ramo comprovadamente impossível da definição, sem alterar o conjunto viável.

Para limites válidos auxiliares (L_i\le d_i\le U_i), utilizados **apenas** no cálculo de Big-M, e uma binária (a_i), a implementação impõe

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le (U_i+\delta)a_i,\quad
c_i\le d_i-(L_i-\delta)(1-a_i),\quad r_i=q_i-c_i,
\]

com (\delta=10^{-7}) como margem numérica conservadora. Se (a_i=0), (c_i=0); se (a_i=1), (c_i=d_i). Os limites auxiliares `deficit_bounds` não são restrições adicionais sobre (d_i); `realized_bounds` tampouco são impostas sobre (r_i).

## Segunda camada e otimização

Com os coeficientes públicos,

\[
FOPT=\beta_0+\sum_{i=1}^{8}\beta_i v_i+\beta_{Z2}\,\operatorname{PWL}_{Z2}(Z),
\qquad FWIT=\gamma_0+\gamma_Z Z.
\]

Maximiza-se (FOPT), sujeito a (FWIT\le\epsilon_{FWIT}). A implementação impõe a desigualdade equivalente (\gamma_ZZ\le\epsilon_{FWIT}-\gamma_0), para evitar a grande constante no lado esquerdo. A escala positiva de (10^{-5}) aplicada ao objetivo do solucionador preserva exatamente o argmax. `FWIT` é recalculado com a fórmula pública na saída.

O único limite de pressão `WBHP_limit_bar` é descrito como validação física externa, não como restrição MILP. Os intervalos implícitos das tabelas decorrem dos domínios públicos e da capacidade; não são acrescentadas outras restrições físicas. Caso a chave opcional `experimental_extension` exista, a implementação acrescenta os limites públicos de regimes, cardinalidade e capacidade de grupo e devolve as binárias em `regimes`.

## Implementação e saída

`solve.py` usa `scipy.optimize.milp` com HiGHS. A chamada é `python3 solve.py --epsilon VALUE --output FILE`. A saída JSON contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT` e `solver_gap`; com a extensão experimental, também `regimes`. `solver_gap` é o gap relativo informado por HiGHS. Para um modelo inviável ou erro do solucionador sem incumbente, a saída conserva as chaves do contrato, indica o status e usa `null` nos resultados numéricos indisponíveis.
