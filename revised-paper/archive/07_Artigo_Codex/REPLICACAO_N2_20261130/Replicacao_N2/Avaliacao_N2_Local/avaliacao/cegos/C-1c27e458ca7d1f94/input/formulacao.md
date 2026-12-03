# Formulação MILP do problema P2 público

Fonte única: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). O modelo maximiza FOPT para o parâmetro `epsilon_FWIT` e inclui a extensão experimental publicada no mesmo arquivo.

## Variáveis e conjunto viável

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. Fixa-se (q_1=79{,}5); para os demais poços, aplicam-se exatamente os intervalos de `decision_variables.domains`. Impõem-se (sum_i q_i\le636) e (FWIT\le\epsilon_{FWIT}). As funções são encadeadas como `requested -> realized -> FOPT/FWIT`.

Definem-se (Q=(\sum_iq_i-600)/20), (o_i=(q_i-80)/20), (Z=(\sum_ir_i-600)/20) e (u_i=(r_i-80)/20). Cada déficit (d_i) é a expressão linear de `layer1_deficit_models`, com os termos `own2` e `Q2` avaliados **pela interpolação linear pública**, não por quadrados analíticos. Coeficientes ausentes valem zero. Em particular,

\[
d_3=-0.015303143431095477+0.19911165548663023o_3
-0.006664634656562543Q+0.17884392421295806P_{own2}(o_3)
+0.019654062343378798P_{Q2}(Q).
\]

Os demais (d_i) usam exatamente os coeficientes do JSON público. A realização é (r_i=q_i-\min\{q_i,\max\{d_i,0\}\}\).

Para cada função (P) tabulada com nós ((x_j,v_j)), criam-se pesos (\lambda_j\ge0) e seletores binários (s_k) para os segmentos consecutivos. Impõem-se (\sum_j\lambda_j=1), (\sum_ks_k=1), (\lambda_j\le s_{j-1}+s_j) (com seletores inexistentes iguais a zero), (x=\sum_jx_j\lambda_j) e (P(x)=\sum_jv_j\lambda_j). Logo, somente os dois nós de um segmento podem ter peso positivo. Isso reproduz exatamente cada trecho linear e proíbe extrapolação. Aplica-se a `own2_INJECT3`, `Q2` e `Z2`.

## Clipping exato

Para cada poço, (t_i=\max(d_i,0)) é representado por um binário (b_i):

\[
t_i\ge0,\quad t_i\ge d_i,\quad
t_i\le d_i+M_i^-(1-b_i),\quad t_i\le M_i^+b_i,
\]

onde (M_i^-=\max(0,-L_i)+10^{-5}) e (M_i^+=\max(0,U_i)+10^{-5}), com ([L_i,U_i]) dado em `deficit_bounds`. Para (c_i=\min(t_i,q_i)), um binário (k_i) satisfaz

\[
c_i\le t_i,\quad c_i\le q_i,\quad
c_i\ge t_i-A_i(1-k_i),\quad c_i\ge q_i-B_i k_i,
\]

com (A_i=\max(0,U_i-q_i^{min})+10^{-5}) e (B_i=q_i^{max}+10^{-5}). Finalmente, (r_i=q_i-c_i). Esses valores de Big-M usam limites válidos fornecidos apenas para esta derivação; `deficit_bounds` e `realized_bounds` **não** são inseridos como restrições adicionais de (d_i) ou (r_i). A pequena margem numérica mantém os M válidos e evita degeneração do presolve em déficits identicamente nulos.

## Objetivo e extensão experimental

\[
FOPT=501555.5938340376+\sum_{i=1}^8\beta_i u_i
-167.73716538798362P_{Z2}(Z),
\qquad FWIT=2159936.0100392425+71980.73309472566Z.
\]

Os (\beta_i) são exatamente os oito valores em `layer2.FOPT.coefficients`. Maximiza-se FOPT. Para `INJECT6`, `INJECT7` e `INJECT8`, o binário experimental (y_i) obedece (q_i\le90+(q_i^{max}-90)y_i) e (q_i\ge q_i^{min}+(90-q_i^{min})y_i). Assim, (y_i=0\Rightarrow q_i\le90), (y_i=1\Rightarrow q_i\ge90), e ambos são possíveis em (q_i=90). Ainda se impõem (\sum_{i=6}^8q_i\le300) e (\sum_{i=6}^8y_i\le2). Os domínios originais permanecem. Não há restrição WBHP: 420 bar é somente validação física externa.

`solve.py` usa `scipy.optimize.milp` com HiGHS. `solver_gap` é o gap relativo informado pelo solver; ótimo aqui significa ótimo do MILP formulado dentro das tolerâncias numéricas, não ótimo físico global.
