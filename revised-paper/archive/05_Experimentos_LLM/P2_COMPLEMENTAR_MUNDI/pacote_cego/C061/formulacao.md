# Formulação MILP exata do problema público P2

Fonte única: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). O parâmetro de entrada é `epsilon_FWIT`. Maximiza-se `FOPT`.

## Variáveis e domínio

Para os oito poços, `q_i` é a vazão solicitada e `r_i` a realizada. Fixa-se `q_1=79.5`; para os demais, usam-se exatamente os intervalos publicados. A única restrição de capacidade é `sum_i q_i <= 636`.

Definem-se `Q=(sum_i q_i-600)/20`, `own_3=(q_3-80)/20`, `Z=(sum_i r_i-600)/20` e `real_i=(r_i-80)/20`. Os déficits `d_i` seguem literalmente os coeficientes da camada 1. Os termos `own2_INJECT3` e `Q2` são os gráficos lineares por partes publicados; os déficits dos poços 2, 4 e 5 são zero.

Para cada poço, `r_i=q_i-clip(d_i,0,q_i)`. A função objetivo e a restrição epsilon são:

```
FOPT = 501555.5938340376
       + sum_i beta_i (r_i-80)/20
       - 167.73716538798362 PWL_Z2(Z)
FWIT = 2159936.0100392425 + 71980.73309472566 Z
maximize FOPT
FWIT <= epsilon_FWIT
```

Os oito `beta_i` e todos os nós e valores de interpolação vêm diretamente do JSON público. A linha epsilon do modelo compilado usa a forma linear equivalente `Z <= (epsilon_FWIT-2159936.0100392425)/71980.73309472566`.

## Gráficos lineares por partes

Para cada uma das três tabelas (`own2_INJECT3`, `Q2`, `Z2`) com nós `(x_j,v_j)`, criam-se pesos contínuos `lambda_j >= 0` e seletores binários `s_j` para cada segmento. Impõem-se:

```
sum_j lambda_j = 1;  sum_j s_j = 1
x = sum_j x_j lambda_j;  y = sum_j v_j lambda_j
lambda_0 <= s_0
lambda_j <= s_(j-1)+s_j                 (0 < j < n-1)
lambda_(n-1) <= s_(n-2)
```

Só os dois pesos de um segmento selecionado podem ser positivos. Logo `y` é exatamente a interpolação linear entre os nós consecutivos, inclusive nos pontos de quebra. Não há extrapolação nem substituição por quadráticas.

As faixas dos nós cobrem o domínio alcançável: `Q` vai de `-8.95` a `1.8`, `own_3` vai de `-1.025` a `3.0125`, e `Z <= 1.8`. Para o extremo inferior de `Z`, sejam `S=sum q_i` e `U_i` os limites superiores auxiliares dos déficits. O déficit do poço 1 é `1.1713666838726333 + 0.595529655325077 (S-600)/20`. Como `S-max(0,d_1(S))` é crescente para `S >= 421`, e os demais déficits positivos não superam seus `U_i`, `sum r_i >= 421-sum_{i != 1} U_i > 398.29821987598`, o limite inferior da tabela `Z2` convertido a vazão. Portanto as tabelas não excluem nenhuma decisão factível.

## Recorte exato dos déficits

Os limites auxiliares publicados satisfazem `d_i <= U_i < min q_i` em cada poço não nulo. Assim, em todo o domínio original, `clip(d_i,0,q_i)=max(0,d_i)`. Para cada um desses poços, criam-se `c_i` contínuo e `y_i` binário, com `L_i,U_i` extraídos de `deficit_bounds`:

```
c_i >= d_i;  c_i >= 0
c_i <= d_i - L_i(1-y_i)
c_i <= U_i y_i
r_i = q_i-c_i
```

Se `y_i=0`, as quatro desigualdades forçam `c_i=0` e `d_i<=0`; se `y_i=1`, forçam `c_i=d_i` e `d_i>=0`. Em `d_i=0`, ambos os regimes são válidos. `deficit_bounds` são usados somente como constantes Big M; não se impõem limites explícitos a `d_i`. `realized_bounds` também não são impostos. `WBHP` é somente validação externa e não integra o MILP.

## Implementação e saída

`solve.py` constrói a matriz esparsa e resolve o MILP com SciPy/HiGHS. `model.json` contém todas as variáveis, linhas e coeficientes do modelo compilado; a linha `epsilon_FWIT` registra a expressão paramétrica do seu limite superior. Executar `python3 solve.py --epsilon VALUE --output FILE` grava `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT` e `solver_gap`; quando há solução, grava também `regimes` por nome de poço. Para déficits identicamente nulos, o regime informado é zero. Status sem solução produzem valores nulos para as grandezas não realizadas. O certificado numérico de otimalidade é o gap relativo informado pelo solucionador.
