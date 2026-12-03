# Formulação MILP exata do problema público P2

Fonte: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). A formulação usa exclusivamente os dados públicos. `model.json` contém a matriz esparsa completa com o lado direito `epsilon_FWIT` simbólico; `solve.py` constrói a mesma matriz para o valor informado e resolve com SciPy/HiGHS.

## Variáveis e domínio

Para cada poço (i\), (q_i\) é a vazão solicitada e (r_i\) a realizada. Impõe-se (q_1=79.5\), os intervalos públicos para (q_2,\ldots,q_8\), e (\sum_i q_i\le636\). Definem-se (Q=(\sum_iq_i-600)/20\), (R=\sum_i r_i\), (Z=(R-600)/20\) e (\operatorname{own}_i=(q_i-80)/20\). Os limites de (Q\), (Z\) e das saídas de interpolação coincidem com os domínios das funções lineares por partes fornecidas; eles são inerentes à definição dessas funções. Os intervalos `deficit_bounds` servem somente aos coeficientes Big M. `realized_bounds` não são impostos como restrições.

## Interpolação linear por partes

Para cada uma das três tabelas públicas `own2_INJECT3`, `Q2` e `Z2`, com nós (x_j\) e valores (v_j\), introduzem-se (\lambda_j\ge0\) e binárias (s_j\) para os segmentos. O grafo é representado por

\[
\sum_j\lambda_j=1,\quad \sum_j s_j=1,\quad
x=\sum_j x_j\lambda_j,\quad t=\sum_jv_j\lambda_j,
\]
\[
\lambda_0\le s_0,\quad \lambda_n\le s_{n-1},\quad
\lambda_j\le s_{j-1}+s_j\quad(0<j<n).
\]

Assim, apenas os dois extremos de um único segmento podem receber peso. Os números decimais dos nós e valores são lidos diretamente do JSON público. Nenhuma tabela é trocada por uma parábola e não há extrapolação.

## Déficits e realização

Os (d_i\) usam exatamente interceptos e coeficientes públicos. Termos ausentes valem zero. Em particular,

\[
d_3=a_3+b_{3,o}\operatorname{own}_3+b_{3,Q}Q+
 b_{3,o2}\operatorname{PWL}_{o2}(\operatorname{own}_3)+
 b_{3,Q2}\operatorname{PWL}_{Q2}(Q).
\]

Os demais déficits usam os termos lineares presentes no JSON. Para os poços com déficit variável, seja ([L_i,U_i]\) o intervalo auxiliar público e (b_i\in\{0,1\}\). A parte positiva (p_i=\max(d_i,0)\) é dada exatamente por

\[
p_i\ge0,\quad p_i\ge d_i,\quad p_i\le U_i b_i,\quad
p_i\le d_i-L_i(1-b_i).
\]

Estes são os únicos usos de (L_i,U_i\): coeficientes Big M. O déficit (d_i\) não recebe limites de variável. Para os poços de déficit identicamente nulo, (r_i=q_i\). Para os demais, (r_i=q_i-p_i\). Os limites superiores públicos de déficit positivo são menores que os menores valores de (q_i\) correspondentes: 2.244 < 79.5, 3.842 < 59.5, 5.583 < 59.5, 5.145 < 59.5 e 5.890 < 59.5. Portanto (p_i<q_i\) em todo o domínio e (q_i-p_i=q_i-\operatorname{clip}(d_i,0,q_i)\) exatamente. O limite (0\le r_i\le\max q_i\) é redundante pela identidade e pelos domínios de (q_i\).

## Camada 2, objetivo e parâmetro

Com (\operatorname{real}_i=(r_i-80)/20\), são usadas as equações públicas

\[
FOPT=\beta_0+\sum_i\beta_i\operatorname{real}_i+
\beta_{Z2}\operatorname{PWL}_{Z2}(Z),\qquad
FWIT=\gamma_0+\gamma_Z Z.
\]

O problema maximiza (FOPT\) sujeito a (FWIT\le\epsilon_{FWIT}\). A interface é `python3 solve.py --epsilon VALUE --output FILE`. O arquivo de saída contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, neste caso experimental, `regimes`.

## Extensão experimental pública

Para (i\in\{6,7,8\}\), (y_i\in\{0,1\}\), (l_i\le q_i\le u_i\) e limiar (T=90\):

\[
q_i\le T+(u_i-T)y_i,\qquad
q_i\ge l_i+(T-l_i)y_i.
\]

Logo (y_i=0\Rightarrow q_i\le90\) e (y_i=1\Rightarrow q_i\ge90\); ambas as escolhas são válidas em 90. Impõem-se (\sum_{i=6}^8 y_i\le2\) e (q_6+q_7+q_8\le300\). As restrições originais continuam válidas. O limite WBHP é apenas de validação externa e não entra na MILP.

## Correspondência no código

`build()` cria os domínios, definições, objetivo e restrições de capacidade; `Model.pwl()` cria os três grafos exatos; `Model.positive_part()` implementa o Big M; `main()` aplica o parâmetro e grava a solução. `model.json` registra todas as variáveis, coeficientes, limites e 114 linhas da formulação. A verificação comportamental pública está em `B/[PROVENANCE_MASKED].py`.
