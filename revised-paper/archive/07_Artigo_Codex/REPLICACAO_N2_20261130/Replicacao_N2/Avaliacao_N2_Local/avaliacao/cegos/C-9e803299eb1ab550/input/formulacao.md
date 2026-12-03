# Formulação MILP pública P2

## Dados e variáveis

Todos os coeficientes, nós e valores PWL são lidos, sem alteração, de `shared/problema_p2_public.json`. Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit, (c_i) o déficit truncado e (r_i) a vazão realizada. (q_1=79{,}5); os demais (q_i) respeitam exatamente os domínios públicos. Impõe-se Σ(q_i\le636). Definem-se (Q=(\sum q_i-600)/20), (R=\sum r_i), (Z=(R-600)/20) e `own_i=(q_i-80)/20`.

## Grafos PWL exatos

Para cada tabela pública (f), com nós (x_0<\dots<x_n) e valores (v_j), há uma binária (b_j) e uma fração contínua (t_j) por segmento (j=0,\dots,n-1):

\[
\sum_j b_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
f(x)=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Esta é a interpolação linear entre nós consecutivos, inclusive nas extremidades; não há extrapolação nem substituição por quadráticas. Aplica-se às tabelas `own2_INJECT3`, `Q2` e `Z2`. O intervalo de (Q) é [-8,95; 1,8], igual às extremidades da tabela `Q2`. `own_INJECT3` cobre exatamente as extremidades de sua tabela. Para (Z), os limites auxiliares de (r_i), juntamente com (R\le\sum q_i\le636), cobrem o intervalo dos nós `Z2` (a diferença de ~5e-13 no extremo inferior decorre do arredondamento decimal publicado). As tabelas não retiram ponto admissível.

## Déficit e truncamento

Cada (d_i) é a expressão afim pública em `own_i` e (Q); para INJECT3 entram ainda `own2_INJECT3(own_3)` e `Q2(Q)` com os coeficientes públicos. Modelos vazios dão (d_i=0). Os limites públicos (L_i,U_i) para déficit são certificados auxiliares para Big-M, nunca restrições independentes. Como (U_i<\min q_i) para todos os poços com déficit, a parcela superior do truncamento em (q_i) nunca é alcançada no conjunto admissível. Portanto (c_i=\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)) e (r_i=q_i-c_i).

Para (L_i<0<U_i), a binária (a_i) representa o ramo positivo:

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le d_i-L_i(1-a_i),\quad c_i\le U_i a_i,\quad a_i\in\{0,1\}.
\]

Para (L_i=U_i=0), (c_i=0). Essas desigualdades descrevem exatamente (c_i=\max(d_i,0)) sob os limites auxiliares válidos; não impõem WBHP nem usam `realized_bounds` como restrições.

## Segunda camada, política e extensão experimental

`FOPT` é o intercepto público mais \(\sum_i\beta_i(r_i-80)/20\) mais \(\beta_{Z2}\operatorname{PWL}_{Z2}(Z)\). `FWIT` é seu intercepto público mais \(\beta_Z Z\). Maximiza-se `FOPT` sujeito a `FWIT <= epsilon_FWIT`.

Quando `experimental_extension` está presente, para cada (i\in\{6,7,8\}), uma binária (y_i) satisfaz
\(q_i\le T+(u_i-T)y_i\) e \(q_i\ge l_i+(T-l_i)y_i\), com (T=90) e domínios públicos ([l_i,u_i]). Assim, (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90); em 90 ambos são possíveis. Impõem-se \(\sum y_i\le2\) e \(q_6+q_7+q_8\le300\). Os domínios originais permanecem. Estas são as únicas restrições adicionais porque a extensão consta do problema público.

`solve.py` usa `scipy.optimize.milp`/HiGHS. `solver_gap` é o gap relativo reportado pelo solver. "optimal" e gap zero referem-se ao MILP formulado, não a uma simulação física. Para epsilon inviável ou falha do solver, o programa termina com erro explícito; não emite resultado artificial.
