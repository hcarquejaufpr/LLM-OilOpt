# Formulação MILP exata para P2 público v3

Fonte única: `shared/problema_p2_public.json`. O parâmetro de cada execução é
`epsilon_FWIT`. O modelo maximiza FOPT e reproduz a interpolação linear dos
valores publicados, sem substituí-la por funções quadráticas.

## Variáveis e restrições físicas publicadas

Para cada poço `i`, `q_i` é a vazão solicitada e `r_i` a realizada. Impomos
`q_1 = 79.5`, os sete intervalos de `decision_variables.domains` e
`sum_i q_i <= 636`. Definimos por igualdades

```
Q = (sum_i q_i - 600)/20
own_3 = (q_3 - 80)/20
Z = (sum_i r_i - 600)/20
```

Os déficits `d_i` seguem exatamente os coeficientes de
`layer1_deficit_models`, usando os três valores interpolados descritos abaixo.
Nos poços com modelo vazio, `d_i = 0` e `r_i = q_i`. Os déficits modelados são
variáveis livres: `deficit_bounds` não é imposto como restrição sobre `d_i`.

## Grafo da interpolação linear

Para cada tabela pública `T` (`own2_INJECT3`, `Q2`, `Z2`), com nós `a_k` e
valores `v_k`, introduzimos pesos contínuos `lambda_k >= 0`, binárias de
segmento `s_j`, argumento `x` e resultado `y`:

```
sum_k lambda_k = 1
sum_j s_j = 1
x = sum_k a_k lambda_k
y = sum_k v_k lambda_k
lambda_k <= s_(k-1) + s_k
```

Nos extremos, o segmento inexistente vale zero. Assim, somente os dois nós
adjacentes do segmento escolhido podem receber peso. Isso representa o grafo
da interpolação exatamente, inclusive nos nós; não permite extrapolação.
As tabelas são aplicadas a `own_3`, `Q` e `Z`, respectivamente. Os nomes
`own2`, `Q2` e `Z2` são rótulos de tabelas, não operações de potência.

## Recorte do déficit

Para cada poço com déficit, seja `L_i, U_i` o par publicado em
`deficit_bounds`. Em todos eles, `U_i` é menor que o limite inferior publicado
de `q_i`. Logo, sobre todo o domínio viável, `clip(d_i, 0, q_i)` coincide com
`max(0, d_i)`. Para `t_i = clip(d_i, 0, q_i)` e binária `b_i`, impomos:

```
r_i = q_i - t_i
t_i >= 0
t_i >= d_i
t_i <= d_i - L_i (1 - b_i)
t_i <= U_i b_i
```

`L_i` e `U_i` servem apenas para os valores Big-M válidos. Nenhum deles é
imposto diretamente a `d_i`. As quatro desigualdades fixam `t_i = 0` quando
`b_i = 0` e `t_i = d_i` quando `b_i = 1`. Assim a igualdade original de `r_i`
é preservada. O resultado `regimes` fornece `b_i` para os poços modelados;
nos poços sem déficit, o valor convencional é zero.

## Objetivo e limite FWIT

Os coeficientes são exatamente os de `layer2`:

```
FOPT = alpha_F + sum_i beta_i (r_i - 80)/20 + beta_Z2 PWL_Z2(Z)
FWIT = alpha_W + beta_Z Z
max FOPT
FWIT <= epsilon_FWIT
```

O código passa ao solver a última desigualdade como
`Z <= (epsilon_FWIT - alpha_W)/beta_Z`, pois `beta_Z > 0`. Na função objetivo,
omite a constante e minimiza `-FOPT/1000`, operação equivalente. `R` no
resultado é `sum_i r_i`. `WBHP` é apenas validação física externa e não entra
na região viável. `realized_bounds` também não é imposto sobre `r_i`.

## Execução e artefatos

```
python3 solve.py --epsilon 1943993.810755 --output resultado.json
```

Requer Python 3, NumPy e SciPy com HiGHS. `model.json` contém os dados fonte,
as variáveis, os coeficientes de cada linha linear e a posição da linha
paramétrica de epsilon. `evidence.json` registra as cinco execuções candidatas
e a reavaliação independente das funções públicas. `solver_gap` é a lacuna
relativa reportada por HiGHS; zero ou pequena lacuna certifica a otimalidade
numérica do MILP. Em caso de inviabilidade ou erro, os campos de solução são
`null` e o status explicita o resultado experimental.
