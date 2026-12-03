# Formulação MILP exata do problema público P2

Fonte única dos parâmetros: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). O termo **exata** refere-se à representação matemática do grafo da interpolação linear e do recorte; a solução numérica do solver está sujeita às suas tolerâncias.

## Variáveis e funções

Para os oito poços, `q_i` é a taxa solicitada e `r_i` a realizada. `q_1=79.5`; os demais `q_i` usam os intervalos públicos. Defina

- `Q = (sum_i q_i - 600)/20` e `own_i = (q_i - 80)/20`;
- `Z = (sum_i r_i - 600)/20` e `real_i = (r_i - 80)/20`;
- `d_i` pela equação de `layer1_deficit_models` para cada poço. Campos ausentes valem zero; `own2` e `Q2` significam os valores **interpolados linearmente** das tabelas públicas, nunca quadrados calculados;
- `c_i = clip(d_i,0,q_i)` e `r_i=q_i-c_i`;
- `FOPT = 501555.5938340376 + sum_i beta_i real_i - 167.73716538798362 PWL_Z2(Z)`, com os oito `beta_i` de `layer2.FOPT.coefficients`;
- `FWIT = 2159936.0100392425 + 71980.73309472566 Z`.

O objetivo é maximizar `FOPT`. As restrições originais são `sum_i q_i <= 636` e `FWIT <= epsilon_FWIT`, além da definição das funções e dos domínios de `q_i`.

## Grafo exato das três funções PWL

Para cada tabela pública `PWL` com nós `(x_j,v_j)`, introduza uma binária `b_j` e uma fração contínua `t_j` por segmento `[j,j+1]`:

```text
sum_j b_j = 1
0 <= t_j <= b_j
x = sum_j (x_j b_j + (x_{j+1}-x_j)t_j)
f = sum_j (v_j b_j + (v_{j+1}-v_j)t_j)
```

Aplique à tabela `own2_INJECT3` no argumento `own_3`, à tabela `Q2` no argumento `Q` e à tabela `Z2` no argumento `Z`. Isto representa inclusive os nós, nos quais qualquer segmento adjacente pode ser selecionado. Não há extrapolação.

## Recorte exato dos déficits

Em todos os poços com modelo de déficit não vazio, a cota superior pública `U_i` de `d_i` é menor que o limite inferior de `q_i`. Logo, em todo o domínio viável, `clip(d_i,0,q_i)=max(0,d_i)`. Com `L_i <= d_i <= U_i` como **certificado de validade de Big-M**, introduza binária `a_i` e `c_i`:

```text
c_i >= 0
c_i >= d_i
c_i <= U_i a_i
c_i <= d_i - L_i(1-a_i)
r_i = q_i - c_i
```

Os intervalos `deficit_bounds` são usados apenas para os coeficientes Big-M. Não há restrição separada `L_i <= d_i <= U_i`. Para modelos de déficit vazios, `d_i=0`, `c_i=0` e `r_i=q_i`. `realized_bounds` não é imposto aos `r_i`.

## Extensão experimental pública

O bloco `experimental_extension` está presente e, portanto, é aplicado. Para `i` em INJECT6, INJECT7 e INJECT8, `y_i` é binária. Se `[l_i,u_i]` é o domínio público de `q_i`, a semântica de limiar 90 é:

```text
q_i <= 90 + (u_i-90)y_i
q_i >= l_i + (90-l_i)y_i
sum_i y_i <= 2
sum_i q_i <= 300   (somente esses três poços)
```

Em `q_i=90`, ambos os regimes são admissíveis. Estas são restrições matemáticas experimentais presentes na fonte pública. WBHP continua exclusivamente como validação física externa.

## Implementação e saída

Execute `python3 solve.py --epsilon VALUE --output FILE`. O script usa `scipy.optimize.milp` (HiGHS), escreve o status e os campos pedidos em JSON, incluindo `regimes` quando existe solução para a extensão experimental. Casos inviáveis ou erros também são gravados como resultados, com campos de solução nulos. `solver_gap` é o gap relativo comunicado pelo solver, não uma medida de erro físico. Os valores em `evidence.json` foram reavaliados diretamente pelas funções públicas, com tolerância absoluta de verificação de `1e-6`.
