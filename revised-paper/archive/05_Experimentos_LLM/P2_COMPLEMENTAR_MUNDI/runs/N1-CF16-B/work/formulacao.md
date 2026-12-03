# Formulação MILP pública P2

Fonte única: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). O parâmetro de entrada é \(\epsilon_{FWIT}\). O objetivo é maximizar \(FOPT\).

## Variáveis e conjunto viável

Para cada poço \(i\), \(q_i\) é a vazão solicitada e \(r_i\) é a realizada. Impõem-se somente \(q_1=79.5\), os intervalos públicos de \(q_2,\ldots,q_8\), \(\sum_iq_i\le636\), \(FWIT\le\epsilon_{FWIT}\), e as igualdades que definem as funções públicas. Defina \(Q=(\sum_iq_i-600)/20\), \(u_i=(q_i-80)/20\), \(R=\sum_ir_i\), \(Z=(R-600)/20\), e \(v_i=(r_i-80)/20\).

O déficit \(d_i\) é a combinação dos coeficientes `intercept`, `own` e `Q` de `layer1_deficit_models`. Para `INJECT3`, somam-se `own2` vezes a interpolação pública de \(u_3\) e `Q2` vezes a interpolação pública de \(Q\). Chaves ausentes têm coeficiente zero. A realização é exatamente \(r_i=q_i-\operatorname{clip}(d_i,0,q_i)\).

As cotas auxiliares públicas de déficit são válidas em todo o conjunto viável e satisfazem \(d_i^{max}<q_i^{min}\) nos poços com déficit não nulo. Portanto, a terceira região da operação `clip` não é alcançável e \(\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)\) em todos os pontos viáveis. Para \(c_i=\max(0,d_i)\) e binária \(a_i\), a formulação usa:

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le d_i+M_i^-(1-a_i),\quad c_i\le M_i^+a_i,
\]

com \(M_i^-=\max(0,-d_i^{min})\), \(M_i^+=\max(0,d_i^{max})\), e \(r_i=q_i-c_i\). Estes valores servem somente como constantes Big-M; `deficit_bounds` e `realized_bounds` não são restrições adicionais. Quando o modelo de déficit está vazio, \(d_i=c_i=0\) e \(r_i=q_i\).

## Interpolação linear exata

Para cada função pública (`own2_INJECT3`, `Q2`, `Z2`), sejam \((x_j,y_j)\) os nós consecutivos. Para cada segmento \(j\), use binária \(b_j\) e variável contínua \(t_j\):

\[
\sum_j b_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
y=\sum_j[y_jb_j+(y_{j+1}-y_j)t_j].
\]

Isto representa exatamente o gráfico da interpolação linear entre nós, incluindo os extremos compartilhados, sem extrapolação. Os valores tabulados são usados literalmente; nenhuma função quadrática os substitui.

## Objetivo e limite

Com os coeficientes públicos da segunda camada,

\[
FOPT=\beta_0+\sum_{i=1}^8\beta_i v_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\qquad FWIT=\gamma_0+\gamma_Z Z.
\]

Maximize \(FOPT\) sujeito a \(FWIT\le\epsilon_{FWIT}\). `WBHP_limit_bar` é destinado apenas à validação externa e não entra no MILP. Se `experimental_extension` existir no arquivo público, a implementação adiciona suas restrições de regimes, cardinalidade e capacidade de grupo e retorna as binárias correspondentes.

## Execução

`python3 solve.py --epsilon VALUE --output FILE` usa SciPy/HiGHS. O JSON contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT` e `solver_gap`; na extensão experimental, contém também `regimes`. Valores reportados para funções são recalculados nos \(q_i\) encontrados pela mesma interpolação linear pública. Em caso inviável, os campos de solução são `null` e o processo termina com código 2.
