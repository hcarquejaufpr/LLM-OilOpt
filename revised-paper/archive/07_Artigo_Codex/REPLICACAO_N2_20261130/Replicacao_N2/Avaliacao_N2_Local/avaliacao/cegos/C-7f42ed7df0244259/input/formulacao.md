# Formulação MILP do problema público P2

Fonte única: `shared/problema_p2_public.json`. O parâmetro de execução é
`epsilon_FWIT`. O modelo maximiza FOPT e inclui a extensão experimental
presente nessa fonte.

## Variáveis e conjunto viável

Para cada poço, `q_i` é a vazão solicitada e `r_i` a realizada. `q_1=79,5`;
para `i=2,...,8`, os limites de `q_i` são os domínios públicos. Impõe-se
`Σq_i ≤ 636`. Defina `Q=(Σq_i−600)/20`, `own_i=(q_i−80)/20`,
`R=Σr_i` e `Z=(R−600)/20`.

Cada déficit `d_i` é exatamente a expressão de `layer1_deficit_models`,
usando as funções PWL públicas `own2_INJECT3(own_3)` e `Q2(Q)` para os
dois termos não lineares de INJECT3. A vazão realizada é
`r_i=q_i−clip(d_i,0,q_i)`.

Os limites auxiliares públicos de déficit têm máximo inferior ao mínimo
de `q_i` para cada poço. Portanto, em todo o conjunto viável,
`clip(d_i,0,q_i)=max(d_i,0)`. Para `L_i≤d_i≤U_i`, introduza binária `b_i`
e `t_i=max(d_i,0)` com:

```text
t_i ≥ d_i,    t_i ≥ 0,
t_i ≤ U_i b_i,
t_i ≤ d_i − L_i(1−b_i),
r_i = q_i − t_i.
```

Quando o déficit é identicamente zero (INJECT2, INJECT4 e INJECT5),
`t_i=0`. Os valores de `deficit_bounds` servem somente aos coeficientes
Big-M. Eles não são impostos como restrições sobre `d_i`; tampouco são
impostos os valores de `realized_bounds` sobre `r_i`.

## Interpolação linear exata

Para cada função pública com nós `(x_j,v_j)`, usa-se uma binária `s_j`
e uma fração contínua `a_j` por segmento, com `Σs_j=1` e
`0≤a_j≤s_j`. O grafo é:

```text
x = Σ[x_j s_j + (x_(j+1)−x_j)a_j],
f(x) = Σ[v_j s_j + (v_(j+1)−v_j)a_j].
```

Aplica-se a `own2_INJECT3`, `Q2` e `Z2`. Isso reproduz os valores
tabulados e a interpolação entre nós, sem extrapolação e sem substituir
as PWL por quadráticas. O domínio do grafo é parte da definição da
função pública.

## Objetivo e limite FWIT

Com `real_i=(r_i−80)/20`:

```text
FOPT = 501555.5938340376 + Σ beta_i real_i
       − 167.73716538798362 Z2(Z),
FWIT = 2159936.0100392425 + 71980.73309472566 Z,
maximizar FOPT sujeito a FWIT ≤ epsilon_FWIT.
```

Os `beta_i` são lidos diretamente de `layer2.FOPT.coefficients`.
Na implementação, a desigualdade FWIT é escrita diretamente em `Z`,
por equivalência algébrica.

## Extensão experimental pública

Para `i∈{INJECT6,INJECT7,INJECT8}`, `y_i∈{0,1}`. Se `y_i=0`,
`q_i≤90`; se `y_i=1`, `q_i≥90`; a igualdade admite os dois regimes.
Com domínio `[l_i,u_i]`, a codificação é:

```text
q_i ≤ 90 + (u_i−90)y_i,
q_i ≥ l_i + (90−l_i)y_i,
Σy_i ≤ 2,   q_6+q_7+q_8 ≤ 300.
```

Essas restrições são matemáticas experimentais. WBHP=420 bar permanece
fora do MILP. O certificado de ótimo e `solver_gap` pertencem ao modelo
MILP formulado, sem interpretação de ótimo físico global.
