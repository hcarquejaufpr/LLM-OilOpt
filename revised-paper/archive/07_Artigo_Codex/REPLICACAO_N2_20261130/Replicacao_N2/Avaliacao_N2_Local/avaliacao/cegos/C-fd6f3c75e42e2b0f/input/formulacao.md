# Formulação MILP exata do problema P2 público v3

Fonte única: `shared/problema_p2_public.json`. Esta implementação inclui a extensão experimental descrita nessa fonte. Todos os números são os coeficientes e nós publicados, sem refit, simulação física ou extrapolação.

## Variáveis e domínio

Para cada poço (i), (q_i) é a vazão solicitada, (r_i) a realizada e (d_i) o déficit da camada 1. (q_1=79,5); os demais (q_i) obedecem exatamente aos domínios do JSON; (sum_i q_i\le636). Definem-se (Q=(\sum_iq_i-600)/20), (Z=(\sum_ir_i-600)/20), `own_i=(q_i-80)/20` e `real_i=(r_i-80)/20`.

Os déficits seguem literalmente `layer1_deficit_models`. Nos poços com modelo vazio, (d_i=0) e (r_i=q_i). Em INJECT3, os termos `own2` e `Q2` são os valores da interpolação linear pública nos argumentos `own_INJECT3` e (Q), respectivamente. Não se usa o quadrado algébrico dessas variáveis.

## Grafo PWL

Para cada tabela pública com nós ((x_j,v_j)), introduzem-se pesos contínuos (\lambda_j\ge0) e seletores binários (s_k\in\{0,1\}) dos segmentos consecutivos:

\[
\sum_j\lambda_j=1,\quad \sum_k s_k=1,\quad
x=\sum_jx_j\lambda_j,\quad f=\sum_jv_j\lambda_j,\quad
\lambda_j\le s_{j-1}+s_j.
\]

Nos extremos, omite-se o seletor inexistente. Assim, apenas dois nós adjacentes podem ter peso positivo; o grafo é exatamente a união dos segmentos fechados, inclusive os extremos compartilhados. A construção é aplicada a `own2_INJECT3`, `Q2` e `Z2`. Seus domínios são os nós públicos; não há extrapolação.

## Clipping exato

Para cada déficit não nulo, (v_i=\max(0,d_i)), (r_i=q_i-v_i), com binário (b_i):

\[
v_i\ge0,\quad v_i\ge d_i,\quad
v_i\le U_i b_i,\quad
v_i\le d_i-L_i(1-b_i).
\]

(L_i,U_i) vêm de `deficit_bounds` exclusivamente como constantes Big-M. Não são adicionados como restrições sobre (d_i). Em todos os poços modelados, (U_i<\min q_i); portanto, (d_i<q_i) em todo o domínio admissível e (\min(\max(d_i,0),q_i)=\max(d_i,0)). Essa redução preserva exatamente `clip(deficit_i,0,q_i)`. `realized_bounds` tampouco são impostas como restrições.

## Extensão experimental

Para (i\in\{6,7,8\}), o binário (y_i) determina o regime por

\[
q_i\le90+(\overline q_i-90)y_i,\qquad
q_i\ge\underline q_i+(90-\underline q_i)y_i.
\]

Na igualdade (q_i=90), ambos os valores de (y_i) são válidos. Impõem-se também (\sum_{i=6}^8 y_i\le2) e (\sum_{i=6}^8q_i\le300). Os domínios originais continuam válidos.

## Saídas e objetivo

(FOPT) é exatamente a expressão linear de `layer2.FOPT`, usando `real_i` e a PWL pública de `Z2`. (FWIT) é exatamente a expressão de `layer2.FWIT`. Maximiza-se (FOPT) sujeito a (FWIT\le\epsilon_{FWIT}). O solver recebe objetivo escalado por 0,001, que preserva o argmax. `solver_gap` é o gap relativo MIP reportado pelo HiGHS; ótimo refere-se apenas a este MILP formulado.

WBHP=420 bar permanece validação física externa e não participa do MILP. Nenhuma restrição adicional de viabilidade ou função quadrática foi introduzida. Para solução retornada, `solve.py` recalcula independentemente (r_i), FOPT e FWIT diretamente do JSON e sinaliza divergências acima de (10^{-4}).
