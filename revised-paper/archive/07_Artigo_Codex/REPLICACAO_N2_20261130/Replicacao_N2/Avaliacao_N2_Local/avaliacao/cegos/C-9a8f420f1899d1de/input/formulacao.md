# Formulação MILP do problema P2 público v3

Fonte única: `shared/problema_p2_public.json`. O modelo usa o horizonte de 3600 dias já incorporado aos coeficientes públicos. A otimização é matemática sobre os surrogates publicados; não executa validação física.

## Variáveis e domínio

Para cada poço (i=1,\ldots,8), (q_i) é a vazão solicitada e (r_i) a vazão realizada. (q_1=79{,}5); os demais (q_i) respeitam exatamente os intervalos de `decision_variables.domains`. A capacidade é (\sum_i q_i\le636). Definem-se

\[
Q=(\sum_i q_i-600)/20,\qquad o_i=(q_i-80)/20,
\qquad Z=(\sum_i r_i-600)/20,\qquad u_i=(r_i-80)/20.
\]

As variáveis (d_i) são os déficits da primeira camada. Para os poços 2, 4 e 5, (d_i=0) e (r_i=q_i). Nos demais, aplicam-se **todos** os coeficientes publicados:

\[
\begin{aligned}
d_1&=a_1+b_{1Q}Q,\\
d_3&=a_3+b_{3o}o_3+b_{3Q}Q+b_{3o2}P_{o2}(o_3)+b_{3Q2}P_{Q2}(Q),\\
d_6&=a_6+b_{6o}o_6+b_{6Q}Q,\\
d_7&=a_7+b_{7o}o_7+b_{7Q}Q,\\
d_8&=a_8+b_{8o}o_8+b_{8Q}Q.
\end{aligned}
\]

Os números exatos são lidos do JSON público, sem reestimar coeficientes. (P_{o2},P_{Q2},P_{Z2}) são as interpolações lineares dos respectivos nós e valores publicados.

## Interpolação exata

Para cada função PWL com nós ((x_k,v_k)), há uma variável binária (s_k) e uma contínua (t_k) por segmento consecutivo:

\[
\sum_k s_k=1,\quad 0\le t_k\le s_k,\quad
x=\sum_k[x_ks_k+(x_{k+1}-x_k)t_k],\quad
P(x)=\sum_k[v_ks_k+(v_{k+1}-v_k)t_k].
\]

Assim, um único segmento é ativado e sua interpolação é exata, inclusive nas extremidades. Os nós cobrem o domínio: (o_3\in[-1{,}025,3{,}0125]), (Q\in[-8{,}95,1{,}8]) e (Z\in[-10{,}085089006201,1{,}8]). O último intervalo decorre dos limites auxiliares válidos para (r_i), sem impor tais limites como restrições adicionais.

## Clipping exato

Para (i\in\{1,3,6,7,8\}), seja (c_i=\operatorname{clip}(d_i,0,q_i)). Os limites públicos (L_i\le d_i\le U_i) são usados **somente** para calcular Big-M. Em todos esses poços, (U_i<\min q_i); portanto, o ramo (d_i>q_i) é impossível no domínio original, e (c_i=\max(0,d_i)). Com binária (b_i):

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i b_i,\quad
c_i\le d_i-L_i(1-b_i),\quad r_i=q_i-c_i.
\]

Se (b_i=0), (d_i\le0,c_i=0); se (b_i=1), (d_i\ge0,c_i=d_i). Em (d_i=0), ambos os valores binários são possíveis. Não há restrição explícita em (d_i) ou (r_i) proveniente de `deficit_bounds` ou `realized_bounds`.

## Restrições experimentais de regime

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}), (T=90), e ([\ell_i,h_i]) é o domínio original de (q_i):

\[
q_i\le T+(h_i-T)y_i,\qquad
q_i\ge\ell_i+(T-\ell_i)y_i,\qquad
\sum_{i=6}^8 y_i\le2,\qquad
\sum_{i=6}^8 q_i\le300.
\]

Na igualdade (q_i=90), ambos os regimes são permitidos. Estas são as restrições matemáticas da extensão experimental pública; não constituem nova validação física.

## Objetivo e limite parametrizado

\[
\max FOPT=\alpha_F+\sum_{i=1}^8\beta_i u_i+\beta_{Z2}P_{Z2}(Z)
\]

sujeito a

\[
FWIT=\alpha_W+\beta_Z Z\le\epsilon_{FWIT}.
\]

Os coeficientes são lidos integralmente de `layer2`. `R` no resultado é (\sum_i r_i\). `solver_gap` é o gap relativo MIP informado pelo HiGHS. `optimal` significa ótimo do MILP formulado dentro das tolerâncias numéricas do solver; não significa ótimo físico global. WBHP de 420 bar permanece exclusivamente uma referência para validação externa e não entra no modelo.

## Execução

```bash
python3 solve.py --epsilon 1943993.810755 --output resultado.json
```

Requer Python 3, NumPy e SciPy com HiGHS. O programa lê apenas o JSON público local. Para inviabilidade ou erro de execução, escreve os campos de saída com valores nulos e o estado correspondente; erros também incluem `error` quando capturados.
