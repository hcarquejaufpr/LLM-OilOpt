# Formulação MILP exata do problema P2 público

Fonte única: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). Todos os números e nós são lidos desse arquivo por `solve.py`. O objetivo é maximizar FOPT, sujeito a `FWIT <= epsilon_FWIT`.

## Variáveis e funções

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) é a realizada. (q_1=79{,}5); os outros (q_i) obedecem exatamente aos domínios públicos. Defina (S=\sum_i q_i), (Q=(S-600)/20), (R=\sum_i r_i), (Z=(R-600)/20), (own_i=(q_i-80)/20) e (real_i=(r_i-80)/20). Impõe-se (S\le636).

Os déficits são as expressões afins da camada 1, com as três avaliações PWL públicas onde indicadas. Em particular,

\[
d_3=\beta_0+\beta_{own}own_3+\beta_Q Q+\beta_{own2}\operatorname{PWL}_{own2}(own_3)+\beta_{Q2}\operatorname{PWL}_{Q2}(Q).
\]

Para os outros poços, usam-se exatamente os termos presentes em `layer1_deficit_models`. Um modelo vazio dá (d_i=0) e (r_i=q_i). Para os demais, (r_i=q_i-c_i), com (c_i=\operatorname{clip}(d_i,0,q_i)). Os limites públicos válidos dão (U_i<\min q_i) para todos esses poços. Logo, em todo ponto factível, (c_i=\max(0,d_i)) é **idêntico** ao clipping completo. Isto não restringe a escolha de (q_i).

Para linearizar esse gráfico, introduza (b_i\in\{0,1\}), (c_i\ge0), e use os limites válidos (L_i,U_i) de `deficit_bounds` apenas nos coeficientes Big-M:

\[
c_i\ge d_i,\qquad c_i\le d_i-L_i(1-b_i),\qquad c_i\le U_i b_i.
\]

Se (b_i=0), essas relações forçam (c_i=0,d_i\le0); se (b_i=1), forçam (c_i=d_i,d_i\ge0). Nenhuma linha separada (L_i\le d_i\le U_i) ou de `realized_bounds` é adicionada. Os limites são certificados para a dedução do Big-M, não novos critérios de factibilidade.

## Interpolação por trechos

Para cada tabela pública ((x_k,v_k)) de `own2_INJECT3`, `Q2` e `Z2`, há uma binária (s_k) e uma fração contínua (t_k) por segmento consecutivo:

\[
\sum_k s_k=1,\quad 0\le t_k\le s_k,\quad
x=\sum_k[x_k s_k+(x_{k+1}-x_k)t_k],\quad
v=\sum_k[v_k s_k+(v_{k+1}-v_k)t_k].
\]

Esta é a união exata dos segmentos lineares, inclusive os nós. Os argumentos estão cobertos pelas tabelas: `own_INJECT3` vai de −1,025 a 3,0125; (Q) vai de −8,95 a no máximo 1,8; (Z\le1,8) porque (r_i\le q_i), e o limite inferior conservador fornecido para (R) coincide com o primeiro nó de `Z2` até a precisão decimal publicada (diferença de (5\times10^{-13})). Não há extrapolação nem substituição por quadráticas.

## Camada 2 e extensão experimental

As igualdades de FOPT e FWIT usam literalmente os coeficientes de `layer2`: (FOPT=\beta_0+\sum_i\beta_i real_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z)) e (FWIT=\gamma_0+\gamma_Z Z). Impõe-se (FWIT\le\epsilon_{FWIT}).

A extensão pública aplica-se a INJECT6–8. Para cada um, (y_i\in\{0,1\}) e, com domínio original ([l_i,u_i]), usa-se (q_i\le90+(u_i-90)y_i) e (q_i\ge l_i+(90-l_i)y_i). Assim, ambos os regimes aceitam (q_i=90). Além disso, (q_6+q_7+q_8\le300) e (y_6+y_7+y_8\le2). `regimes` reporta esses (y_i). WBHP permanece exclusivamente uma validação física externa e não entra no MILP.

## Execução

`python3 solve.py --epsilon VALUE --output FILE` usa `scipy.optimize.milp` (HiGHS), com tolerância relativa solicitada de gap `1e-9`. O JSON de saída contém os campos exigidos e, para esta especificação, `regimes`. Após a solução, o script recalcula (r_i,R,FOPT,FWIT) diretamente das tabelas públicas e sinaliza divergência. `solver_gap` é o gap relativo informado pelo resolvedor, não uma garantia de exatidão aritmética dos decimais.
