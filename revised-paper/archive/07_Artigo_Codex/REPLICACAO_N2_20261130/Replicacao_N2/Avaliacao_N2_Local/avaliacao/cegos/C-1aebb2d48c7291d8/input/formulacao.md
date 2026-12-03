# Formulação MILP do problema público P2 v3

Fonte única: `shared/problema_p2_public.json`. O parâmetro de execução é `epsilon_FWIT`.

## Variáveis e funções

Para cada poço (i\), (q_i\) é a vazão solicitada e (r_i\) a realizada. Define-se

\[
Q=(\sum_i q_i-600)/20,\quad o_3=(q_3-80)/20,\quad
R=\sum_i r_i,\quad Z=(R-600)/20.
\]

As três funções PWL públicas, (p_o(o_3)\), (p_Q(Q)\) e (p_Z(Z)\), usam **exatamente** os nós e valores do JSON. Para cada função com nós (x_0<\cdots<x_n\) e valores (v_k\), há binários (s_k\) e contínuas (t_k\), (k=0,\ldots,n-1\):

\[
\sum_k s_k=1,\quad 0\le t_k\le s_k,\quad
x=\sum_k[x_k s_k+(x_{k+1}-x_k)t_k],\quad
p(x)=\sum_k[v_k s_k+(v_{k+1}-v_k)t_k].
\]

Logo, um único segmento é escolhido, inclusive nos nós compartilhados; não há extrapolação nem substituição por função quadrática.

Os déficits (d_i\) são as expressões de `layer1_deficit_models`, usando (Q\), (o_i=(q_i-80)/20\), (p_o(o_3)\) no termo `own2` de INJECT3 e (p_Q(Q)\) no termo `Q2` de INJECT3. Coeficientes ausentes são zero. Para INJECT2, INJECT4 e INJECT5, (d_i=0\) e (r_i=q_i\).

Para cada outro poço, (L_i,U_i\) são os `deficit_bounds` públicos, usados **somente** como constantes Big-M. Como (U_i<\min q_i\) em todos esses poços, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\). Introduz-se (c_i\) e binário (b_i\):

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i b_i,\quad
c_i\le d_i-L_i(1-b_i),\quad r_i=q_i-c_i.
\]

Essas desigualdades representam exatamente o clipping no domínio público. Os limites auxiliares não são impostos como restrições independentes a (d_i\) ou (r_i\).

## Objetivo e conjunto viável

\[
\max\ FOPT=\beta_0+\sum_{i=1}^8\beta_i(r_i-80)/20+\beta_{Z2}p_Z(Z),
\]

\[
FWIT=\gamma_0+\gamma_Z Z\le\epsilon_{FWIT}.
\]

Todos os coeficientes vêm de `layer2`. Aplicam-se (q_1=79.5\), os sete intervalos públicos de `decision_variables.domains` e (\sum_i q_i\le636\).

A extensão experimental pública define binários (y_i\) para INJECT6, INJECT7 e INJECT8, com limiar (T=90\), limites de domínio \(\ell_i,u_i\):

\[
q_i\le T+(u_i-T)y_i,\qquad
q_i\ge\ell_i+(T-\ell_i)y_i,\qquad
\sum_{i=6}^8 y_i\le2,\qquad
\sum_{i=6}^8 q_i\le300.
\]

Em (q_i=T\), ambos os valores binários são admissíveis. O arquivo de saída registra os valores escolhidos pelo solver. WBHP é apenas validação física externa e não integra este MILP.

## Implementação e solução

`solve.py` usa `scipy.optimize.milp` (HiGHS), sem acesso à rede. Executar:

```sh
python3 solve.py --epsilon 1943993.810755 --output resultado.json
```

`status=optimal` significa ótimo do MILP formulado dentro das tolerâncias numéricas; `solver_gap` registra o gap relativo informado pelo solver. O resultado não constitui validação física. `status=infeasible` ou um erro também é um resultado experimental e é gravado no arquivo de saída quando um caminho de saída válido é fornecido.
