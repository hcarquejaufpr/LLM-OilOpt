# Formulação MILP exata do problema público P2

## Fonte e escopo

A única instância lida por `solve.py` é `shared/problema_p2_public.json`. Para cada `--epsilon`, maximiza-se FOPT sob `FWIT ≤ epsilon_FWIT`. A extensão experimental presente no JSON é aplicada. Não há restrição de WBHP, nem uso de OPM. Os limites auxiliares de déficit e vazão realizada servem apenas para demonstrar validade da linearização; eles não são impostos como restrições de viabilidade.

## Variáveis e conjunto viável

Para cada poço (i=1,\ldots,8), (q_i) é a vazão solicitada, (d_i) o déficit, (h_i=\operatorname{clip}(d_i,0,q_i)) e (r_i=q_i-h_i). Fixa-se (q_1=79{,}5), aplicam-se exatamente os intervalos públicos para (q_2,\ldots,q_8), e (\sum_iq_i\le636). Definem-se

\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_ir_i,\quad Z=(R-600)/20,\quad u_i=(r_i-80)/20.
\]

Cada déficit d_i usa os coeficientes publicados de intercepto, o_i, Q, da tabela `own2_INJECT3` avaliada em o_3 e da tabela `Q2` avaliada em Q; termos ausentes têm coeficiente zero. Os nomes com “2” identificam tabelas, não uma operação quadrática. Para cada tabela, os valores são obtidos por interpolação linear consecutiva, sem extrapolação.

Os limites auxiliares publicados certificam (d_i<q_i) em todo o domínio: o maior limite superior de déficit é (5{,}889184739362), inferior ao menor limite inferior de (q_i), (34{,}5). Logo (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)) em todos os pontos viáveis. Para limites válidos (L_i\le d_i\le U_i), a variável binária (a_i) nos casos (L_i<0<U_i) satisfaz

\[
h_i\ge0,\quad h_i\ge d_i,\quad
h_i\le d_i-L_i(1-a_i),\quad h_i\le U_i a_i.
\]

Se (L_i\ge0), usa-se (h_i=d_i); se (U_i\le0), usa-se (h_i=0). Assim (r_i=q_i-h_i) representa exatamente a função pública. Nenhum limite auxiliar é acrescentado como restrição sobre (d_i) ou (r_i).

## Interpolação por segmentos

Para cada tabela com nós ((x_j,v_j)), cria-se uma binária (b_j) e uma fração contínua (t_j\in[0,1]) por intervalo consecutivo. Impõem-se

\[
\sum_jb_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
f=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Portanto somente um segmento pode atuar; a formulação representa o gráfico da interpolação publicada, inclusive nos nós compartilhados. Ela é usada para `own2_INJECT3`, `Q2` e `Z2`.

## Objetivo e limite parametrizado

\[
\mathrm{FOPT}=\beta_0+\sum_{i=1}^8\beta_i u_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\qquad
\mathrm{FWIT}=\gamma_0+\gamma_Z Z.
\]

Os coeficientes são lidos do JSON. O objetivo é maximizar FOPT e a restrição parametrizada é (\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}).

## Extensão experimental

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}). Com (l_i,u_i) dados pelos domínios públicos e limiar (T=90), impõem-se

\[
q_i\le T+(u_i-T)y_i,\quad q_i\ge l_i+(T-l_i)y_i,\quad
\sum_{i=6}^8y_i\le2,\quad\sum_{i=6}^8q_i\le300.
\]

Em (q_i=T), ambos os valores binários são permitidos. As variáveis `regimes` na saída informam o regime escolhido pelo solver. Estas são as restrições experimentais expressas no JSON; não representam validação física adicional.

## Solução e precisão

`solve.py` monta o MILP em SciPy/HiGHS, com `mip_rel_gap=1e-9` e limite de 110 s. `solver_gap` reproduz o gap relativo reportado. O status `optimal` só é emitido quando o solver declara otimalidade; se houver solução antes do limite, emite-se `feasible`. Os números em ponto flutuante obedecem às tolerâncias numéricas do solver. Para problemas sem solução retornada, o arquivo de saída contém status de falha e campos numéricos nulos, com código de saída 1.
