# Formulação MILP exata do problema público P2

Fonte numérica: `shared/problema_p2_public.json` (esquema v3). O parâmetro de
execução é `epsilon_FWIT`. O modelo maximiza FOPT. O arquivo `model.json`
contém as variáveis, os coeficientes, os limites e as linhas efetivamente
construídos por `solve.py`; `null` significa limite infinito.

## Variáveis e domínio público

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) é a realizada.
(q_1=79.5), e (q_2,\ldots,q_8) respeitam exatamente os intervalos
publicados. Impõe-se (\sum_i q_i\le636). Definem-se

\[
 Q=(\sum_i q_i-600)/20,\quad o_i=(q_i-80)/20,\quad
 R=\sum_i r_i,\quad Z=(R-600)/20.
\]

Os limites declarados para (Q) e (Z) em `solve.py` são os extremos dos
nós públicos. Os domínios de (q), a capacidade e os limites auxiliares
publicados para (r) garantem que essas expressões ficam nesses intervalos.
O domínio fechado dos nós também é intrínseco à interpolação sem extrapolação.

## Interpolação linear exata

Para cada tabela (f\in\{\text{own2_INJECT3},Q2,Z2\}), com nós
((x_j,v_j)), usam-se pesos contínuos (\lambda_j\ge0) e seletores
binários (s_k) para segmentos consecutivos:

\[
\sum_j\lambda_j=1,\quad \sum_k s_k=1,\quad
x=\sum_j x_j\lambda_j,\quad y_f=\sum_j v_j\lambda_j,\quad
\lambda_j\le s_{j-1}+s_j.
\]

Seletores fora da faixa (0,\ldots,n-2) são zero. Logo somente as duas
extremidades de um segmento podem ter peso positivo. Isto é exatamente o
gráfico interpolado, inclusive nos nós; não se usam as funções quadráticas
subjacentes nem extrapolação.

## Déficit e realização

Cada déficit (d_i) usa exatamente os termos e coeficientes da camada 1:
intercepto, (o_i), (Q) e, apenas para INJECT3, os valores interpolados
(y_{own2}) e (y_{Q2}). Termos ausentes têm coeficiente zero.

Os limites públicos auxiliares (L_i\le d_i\le U_i) são usados somente
para calcular os Big-M. Para todos os poços, (U_i<\min q_i). Portanto,
(\min(\max(d_i,0),q_i)=\max(d_i,0)) em todo ponto factível público.
Com (t_i=\max(d_i,0)), o modelo impõe (r_i=q_i-t_i). Para (L_i<0<U_i),
um binário (b_i) satisfaz

\[
t_i\ge0,\quad t_i\ge d_i,\quad
t_i\le U_i b_i,\quad t_i\le d_i-L_i(1-b_i).
\]

Os poços com déficit identicamente zero têm (d_i=t_i=0). Os limites de
déficit e os limites publicados de realização **não** aparecem como
restrições adicionais sobre (d_i) ou (r_i). O limite auxiliar de (t_i)
é válido pela própria definição de máximo.

## Objetivo, parâmetro e extensão

Com os coeficientes públicos da camada 2,

\[
FOPT=\alpha_F+\sum_{i=1}^8\beta_i(r_i-80)/20+\beta_{Z2}y_{Z2},
\qquad FWIT=\alpha_W+\beta_Z Z.
\]

O solver minimiza o negativo dos termos variáveis de FOPT; omitir a
constante não altera o ótimo. A linha paramétrica é
(\beta_Z Z\le\epsilon_{FWIT}-\alpha_W).

Se a fonte pública contiver `experimental_extension`, o modelo cria um
binário (y_i) por poço da extensão. Para limiares (T) e domínio
([l_i,u_i]), as linhas
(q_i-(T-l_i)y_i\ge l_i) e
(q_i-(u_i-T)y_i\le T) representam exatamente
(y_i=0\Rightarrow q_i\le T) e
(y_i=1\Rightarrow q_i\ge T). Também são impostas a cardinalidade e a
capacidade do grupo publicadas. `regimes` aparece na saída nessa situação.
A fonte v3 presente não contém essa extensão.

Nenhuma restrição de WBHP é adicionada; a validação de WBHP é externa.
`status=optimal` é o certificado numérico do HiGHS com a lacuna informada
em `solver_gap`; a formulação do conjunto factível é exata, sujeita às
tolerâncias numéricas normais do solver.
