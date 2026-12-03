# Formulação MILP exata do problema público P2

A fonte de dados é `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). O modelo maximiza `FOPT` para um parâmetro real finito `epsilon_FWIT`. Todas as igualdades abaixo usam os coeficientes da fonte, sem arredondamento intencional.

## Variáveis e conjunto viável

Para os oito poços, `q_i` é a vazão solicitada e `r_i` a realizada. `q_1=79.5`; para `i=2,...,8`, os intervalos de `q_i` são exatamente os publicados. Impõe-se `sum_i q_i <= 636`. Definem-se `Q=(sum_i q_i-600)/20`, `own_i=(q_i-80)/20`, `R=sum_i r_i` e `Z=(R-600)/20`.

O déficit `d_i` é a função da primeira camada publicada. Para poços sem coeficientes, `d_i=0` e `r_i=q_i`. Para os demais, `d_i=intercept_i+own_i_coef*own_i+Q_coef*Q`, com os dois termos adicionais de `INJECT3`, `own2_coef*PWL_own2(own_3)` e `Q2_coef*PWL_Q2(Q)`. Cada PWL usa estritamente os nós e valores publicados.

A definição física é `r_i=q_i-clip(d_i,0,q_i)`. Os limites auxiliares publicados para os déficits demonstram, em todos os poços, `d_i < min(q_i)`; o maior limite superior de déficit é 5.889184739362 e o menor limite inferior de vazão nos poços correspondentes é 59.5. Logo, em todo o conjunto viável original, `clip(d_i,0,q_i)=max(d_i,0)`. Essa equivalência permite codificar a função completa sem impor `deficit_bounds` ou `realized_bounds` como restrições.

## Interpolação linear por segmentos

Para cada função com nós `(x_j,y_j)`, `j=0,...,n`, criam-se binárias `s_j` e contínuas `t_j`, `j=0,...,n-1`. Impõem-se

- `sum_j s_j=1`, `0<=t_j<=s_j`;
- `x=sum_j [x_j*s_j+(x_{j+1}-x_j)*t_j]`;
- `y=sum_j [y_j*s_j+(y_{j+1}-y_j)*t_j]`.

Isso representa exatamente a união dos segmentos fechados e permite ambos os segmentos adjacentes em um nó, com o mesmo valor. Não há extrapolação. É aplicado separadamente a `own2_INJECT3`, `Q2` e `Z2`. Os intervalos dos nós cobrem os argumentos definidos pelos domínios e capacidade públicos; `Z2` cobre a faixa de `Z` indicada pelos limites auxiliares publicados, até precisão decimal dos nós.

## Clipping por Big-M válido

Para cada poço com déficit não nulo, seja `c_i=max(d_i,0)` e `b_i` binária. Com `[L_i,U_i]` dos limites auxiliares publicados, `M_i^- = max(0,-L_i)` e `M_i^+ = max(0,U_i)`. Impõem-se

- `c_i>=0`, `c_i>=d_i`;
- `c_i<=M_i^+ b_i`;
- `c_i<=d_i+M_i^-(1-b_i)`;
- `r_i=q_i-c_i`.

Esses limites são usados exclusivamente para calcular constantes válidas. Não são adicionadas restrições `L_i<=d_i<=U_i` ou limites auxiliares em `r_i`.

## Segunda camada e objetivo

`FWIT = 2159936.0100392425 + 71980.73309472566*Z` e `FWIT<=epsilon_FWIT`. `FOPT = 501555.5938340376 + sum_{i=1}^8 beta_i*(r_i-80)/20 - 167.73716538798362*PWL_Z2(Z)`, com cada `beta_i` lido da fonte. Maximiza-se `FOPT`. Os valores de `WBHP` são apenas para validação externa e não entram no MILP.

Se a fonte contiver `experimental_extension`, são introduzidas as binárias de regime e suas condições de limiar, cardinalidade e capacidade de grupo publicadas. A versão atual da fonte não contém essa extensão.

## Implementação e saída

`solve.py` lê a fonte em cada execução, constrói a matriz MILP e usa `scipy.optimize.milp` (HiGHS). `model.json` é um retrato verificável das variáveis, limites, integralidade, objetivo e linhas da matriz para esta versão da fonte; a linha `FWIT<=epsilon_FWIT` tem RHS simbólico. A interface é `python3 solve.py --epsilon VALUE --output FILE`. Para solução encontrada, a saída contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT` e `solver_gap`, além de `regimes` quando aplicável. Instâncias inviáveis retornam `status=infeasible` e valores de solução nulos.
