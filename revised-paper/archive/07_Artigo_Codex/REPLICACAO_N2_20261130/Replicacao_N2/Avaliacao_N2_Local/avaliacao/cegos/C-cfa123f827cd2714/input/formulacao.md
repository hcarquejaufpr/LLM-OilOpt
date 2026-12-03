# Formulação MILP pública P2 v3

## Conjuntos, parâmetros e objetivo

Os oito poços são (I=\{1,\ldots,8\}). A entrada é `shared/problema_p2_public.json`; (\epsilon=\epsilon_{FWIT}\) é fornecido na linha de comando. O modelo maximiza (FOPT). Todos os coeficientes, nós e valores de interpolação são lidos sem alteração da entrada pública.

As vazões solicitadas obedecem a (q_1=79{,}5), aos intervalos públicos (\underline q_i\le q_i\le\overline q_i) para (i=2,\ldots,8), e a (\sum_i q_i\le636). Definem-se (Q=(\sum_i q_i-600)/20) e (o_i=(q_i-80)/20).

## Interpolação linear exata

Para cada tabela pública (f), com nós (x_0<\cdots<x_n) e valores (v_0,\ldots,v_n), cada segmento (j=0,\ldots,n-1) tem binária (b_j) e coordenada (t_j\in[0,1]):

\[
\sum_j b_j=1,\qquad 0\le t_j\le b_j,\qquad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\qquad
f(x)=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Essa é a união exata dos segmentos fechados; um nó comum pode ter duas representações binárias, com o mesmo valor de função. Não há extrapolação. São usadas, separadamente, as tabelas `own2_INJECT3` em (o_3), `Q2` em (Q) e `Z2` em (Z). Os nomes históricos `own2`, `Q2` e `Z2` designam as **interpolantes públicas**, não quadrados analíticos.

## Déficit e vazão realizada

Para cada poço, (d_i) é a soma afim dos termos publicados em `layer1_deficit_models`: intercepto, coeficientes de (o_i) e (Q), e, para o poço 3, coeficientes das interpolantes `own2_INJECT3` e `Q2`. Os modelos vazios dão (d_i=0).

A relação pública é (r_i=q_i-\operatorname{clip}(d_i,0,q_i)). Os limites auxiliares públicos certificam (U_i<\underline q_i) para todo poço. Portanto, em todo o domínio público, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). Para (L_i<0<U_i), a formulação usa (c_i\ge0), binária (h_i) e:

\[
c_i\ge d_i,\qquad c_i\le d_i-L_i(1-h_i),\qquad c_i\le U_i h_i,\qquad r_i=q_i-c_i.
\]

Se (h_i=0), as desigualdades implicam (c_i=0\) e (d_i\le0); se (h_i=1), implicam (c_i=d_i\ge0). Para os poços com déficit identicamente zero, (c_i=0). Os valores `deficit_bounds` são usados **somente como constantes Big-M** e na verificação (U_i<\underline q_i); não são impostos como limites sobre (d_i). Os `realized_bounds` não são impostos sobre (r_i).

## Camada 2 e restrição epsilon

Definem-se (R=\sum_i r_i) e (Z=(R-600)/20). Com os coeficientes públicos:

\[
FOPT=\beta_0+\sum_{i=1}^8\beta_i(r_i-80)/20+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\]
\[
FWIT=\gamma_0+\gamma_Z Z,\qquad FWIT\le\epsilon.
\]

## Extensão experimental de regimes

Como a entrada pública contém `experimental_extension`, cada (i\in\{6,7,8\}) recebe (y_i\in\{0,1\}). Com limiar (T=90):

\[
q_i\le T+(\overline q_i-T)y_i,\qquad
q_i\ge\underline q_i+(T-\underline q_i)y_i,\qquad
\sum_{i=6}^8y_i\le2,\qquad
q_6+q_7+q_8\le300.
\]

Na igualdade (q_i=T), ambos os valores binários são válidos. A extensão acrescenta precisamente as restrições matemáticas publicadas; WBHP permanece uma validação física externa e não entra no MILP.

## Solução e saída

`python3 solve.py --epsilon VALUE --output FILE` resolve o MILP pelo HiGHS da instalação local do SciPy. O status `optimal` significa ótimo global do **MILP formulado**, sujeito às tolerâncias numéricas do solver. `solver_gap` é o gap relativo informado pelo solver. A saída inclui as vazões solicitadas e realizadas, (R), (FOPT), (FWIT), (\epsilon) e os três regimes. Se não houver solução, o arquivo registra status e métricas nulas.
