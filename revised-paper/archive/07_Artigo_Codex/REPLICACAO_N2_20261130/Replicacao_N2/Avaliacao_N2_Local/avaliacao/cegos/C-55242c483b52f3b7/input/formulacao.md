# Formulação MILP exata do problema P2 público

Fonte única: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). O programa lê esse arquivo a cada execução. `epsilon_FWIT` é parâmetro da interface, não um valor fixado no modelo.

## Variáveis e domínio

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. (q_1=79{,}5); os demais intervalos são exatamente os de `decision_variables.domains`. Impõem-se (sum_iq_i\le636), (FWIT\le\epsilon_{FWIT}) e as igualdades funcionais abaixo.

Na extensão experimental, (y_i\in\{0,1\}) para (i\in\{6,7,8\}), com (q_i\le90+(u_i-90)y_i) e (q_i\ge l_i+(90-l_i)y_i). Assim, (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90); ambas as escolhas são possíveis em (q_i=90). Também se impõem (sum_{i=6}^8 y_i\le2) e (q_6+q_7+q_8\le300). Os domínios originais continuam válidos.

## Funções exatas

Defina (Q=(\sum_iq_i-600)/20), (o_i=(q_i-80)/20), (R=\sum_ir_i) e (Z=(R-600)/20). Os déficits seguem literalmente os coeficientes de `layer1_deficit_models`: intercepto, termo `own` multiplicando (o_i), termo `Q` multiplicando (Q), e, para INJECT3, `own2` multiplicando (P_{own2}(o_3)) e `Q2` multiplicando (P_{Q2}(Q)). Os modelos vazios têm déficit zero.

Cada (P) é o **gráfico da interpolação linear** dos nós e valores publicados, sem extrapolação. Para os segmentos (j=0,\ldots,n-2), são criados (b_j\in\{0,1\}) e (0\le t_j\le b_j), com (sum_jb_j=1),

\[
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\qquad
P(x)=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Isso seleciona um segmento e interpola dentro dele, incluindo nós compartilhados. É aplicado às três funções `own2_INJECT3`, `Q2` e `Z2`. Nenhum quadrado analítico substitui uma dessas funções.

Para cada déficit não vazio (d_i), a função publicada é (r_i=q_i-\operatorname{clip}(d_i,0,q_i)). Os limites auxiliares públicos satisfazem (U_i<\min q_i) nesses poços; logo, em todo o domínio público, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). Para (c_i=\max(d_i,0)), (z_i\in\{0,1\}), e limites públicos válidos (L_i\le d_i\le U_i), usa-se

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i z_i,\quad
c_i\le d_i-L_i(1-z_i),\quad r_i=q_i-c_i.
\]

Os limites de déficit entram **somente** nos coeficientes Big-M. `realized_bounds` não entra no MILP. Nenhum deles é acrescentado como restrição autônoma. Para os três modelos vazios, (r_i=q_i).

Com (a_i) e (a_Z) de `layer2.FOPT.coefficients`,

\[
FOPT=a_0+\sum_{i=1}^8a_i(r_i-80)/20+a_ZP_{Z2}(Z),
\qquad FWIT=w_0+w_ZZ.
\]

O objetivo é **maximizar FOPT**. O retorno `solver_gap` é o gap relativo reportado pelo HiGHS para o MILP formulado. Gap zero certifica o ótimo desse MILP, sem afirmação de ótimo físico. WBHP não integra o modelo.

## Cobertura dos gráficos

Os nós cobrem os argumentos possíveis: (q_3\in[59{,}5,140{,}25]) dá (o_3\in[-1{,}025,3{,}0125]), exatamente os extremos de `own2_INJECT3`; a soma dos mínimos de (q) é 426, logo (Q\ge-8{,}7>-8{,}95), e a capacidade dá (Q\le1{,}8). A soma dos máximos positivos dos limites auxiliares de déficit é menor que 23; portanto (R>403), (Z>-9{,}85>-10{,}085089006201), e (R\le\sum q\le636) dá (Z\le1{,}8). Assim, os gráficos não eliminam pontos do conjunto viável público.

## Interface e verificação

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, na extensão, `regimes`. `B/public_tdd.py` foi executado primeiro sem `solve.py` (vermelho) e depois com o MILP (verde); os registros estão em `B/tdd_red.log` e `B/tdd_green.log`. `evidence.json` relaciona R01–R04 com implementação e verificação.
