# Formulação MILP exata do problema público P2

Fonte única: `shared/problema_p2_public.json`. A extensão `experimental_extension` está presente no arquivo e, por isso, integra o conjunto viável desta entrega.

## Variáveis e funções

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. (q_1=79{,}5), os demais (q_i) pertencem aos intervalos públicos, e ∑(q_i\le636). Definem-se (Q=(\sum q_i-600)/20), (o_i=(q_i-80)/20), (Z=(\sum r_i-600)/20). Cada déficit (d_i) é exatamente a expressão de `layer1_deficit_models`, onde `own2_INJECT3` e `Q2` significam as interpolações lineares dos respectivos pares de nós e valores publicados. Então (c_i=\operatorname{clip}(d_i,0,q_i)) e (r_i=q_i-c_i).

Para cada função por trechos (v=f(x)), criam-se (\lambda_j\ge0) para os nós e (b_k\in\{0,1\}) para os segmentos. Impõem-se (\sum_j\lambda_j=1), (\sum_k b_k=1), (x=\sum_j x_j\lambda_j), (v=\sum_j v_j\lambda_j) e (\lambda_j\le b_{j-1}+b_j), omitindo os índices inexistentes. Isso representa exatamente a união dos segmentos fechados, inclusive seus extremos comuns. A construção é usada nas três funções públicas `own2_INJECT3`, `Q2` e `Z2`. Nenhuma delas é substituída por quadrática.

Os limites públicos dos déficits certificam que (d_i<q_i) em todo o domínio, pois cada limite superior de déficit é menor que o limite inferior de (q_i). Logo (\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)) em todo ponto viável original. Para (L_i\le d_i\le U_i), com (z_i\in\{0,1\}), a representação exata é (c_i\ge0), (c_i\ge d_i), (c_i\le U_i z_i), (c_i\le d_i-L_i(1-z_i)). Os limites (L_i,U_i) entram somente como constantes válidas de Big‑M; não são acrescentadas restrições de viabilidade sobre (d_i). Nos poços de déficit identicamente nulo, (c_i=0). `realized_bounds` não são impostas.

(FOPT=\beta_0+\sum_i\beta_i(r_i-80)/20+\beta_{Z2}\,PWL_{Z2}(Z)), com todos os coeficientes de `layer2.FOPT`. (FWIT=\gamma_0+\gamma_Z Z\). Maximiza-se (FOPT) sujeito a (FWIT\le\epsilon_{FWIT}). A implementação divide apenas os coeficientes variáveis do objetivo por 1000, preservando exatamente o argmax; o valor de saída é recalculado na escala original.

## Extensão experimental pública

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}), com (a_i\le q_i\le b_i) do domínio original, impõe-se (q_i\le90+(b_i-90)y_i) e (q_i\ge a_i+(90-a_i)y_i). Assim, (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90); ambos são admitidos quando (q_i=90). Também (\sum_{i=6}^8 y_i\le2) e (q_6+q_7+q_8\le300). Não há outra restrição física ou de WBHP no MILP.

`solve.py` usa `scipy.optimize.milp`/HiGHS. A tolerância numérica do solver não altera a formulação matemática. `solver_gap` é a lacuna relativa relatada pelo solver para o MILP, não uma medida de ótimo físico.
