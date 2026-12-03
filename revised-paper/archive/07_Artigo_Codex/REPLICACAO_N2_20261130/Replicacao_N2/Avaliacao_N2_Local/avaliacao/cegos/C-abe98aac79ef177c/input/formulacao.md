# Formulação MILP exata do problema P2 público

Fonte única: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). O parâmetro de execução é `epsilon_FWIT`. O modelo maximiza FOPT, conserva a arquitetura **taxas solicitadas → taxas realizadas → FOPT/FWIT** e inclui a extensão experimental publicada.

## Variáveis e conjunto viável

Para cada poço, `q_i` é a taxa solicitada e `r_i` a realizada. Impõe-se `q_1=79.5`, os domínios públicos de `q_2,…,q_8` e `Σ_i q_i≤636`. Definem-se `Q=(Σ_i q_i−600)/20`, `own_i=(q_i−80)/20`, `Z=(Σ_i r_i−600)/20` e `real_i=(r_i−80)/20`.

Os déficits seguem literalmente os coeficientes de `layer1_deficit_models`. Em particular, o déficit de INJECT3 contém os valores *interpolados* `own2_INJECT3=PWL(own_3)` e `Q2=PWL(Q)`. Para modelos de déficit vazios, `d_i=0`. A relação realizada é `r_i=q_i−clip(d_i,0,q_i)`.

A extensão experimental impõe, para INJECT6–8, `y_i∈{0,1}` com `y_i=0 ⇒ q_i≤90` e `y_i=1 ⇒ q_i≥90`; ambas as escolhas são possíveis em `q_i=90`. Também impõe `Σy_i≤2` e `q_6+q_7+q_8≤300`. Os domínios originais continuam válidos. A implementação lineariza as implicações por `q_i≤90+(U_i−90)y_i` e `q_i≥L_i+(90−L_i)y_i`, com `L_i,U_i` do domínio original.

## Interpolação linear exata

Para cada tabela pública (`own2_INJECT3`, `Q2`, `Z2`) e trecho `j` entre nós adjacentes `(x_j,v_j)` e `(x_{j+1},v_{j+1})`, usam-se binário `b_j` e posição `t_j`:

```text
Σ_j b_j = 1,       0 ≤ t_j ≤ b_j
x = Σ_j [x_j b_j + (x_{j+1}−x_j)t_j]
y = Σ_j [v_j b_j + (v_{j+1}−v_j)t_j]
```

Assim `(x,y)` pertence exatamente ao gráfico interpolado, incluindo os nós e sem extrapolação. Os valores tabulados, inclusive seus arredondamentos decimais, são usados diretamente. Nenhum quadrático substitui a interpolação.

## Recorte exato do déficit

Os limites públicos auxiliares `L_i≤d_i≤U_i` fornecem somente constantes Big-M; **não** são impostos como restrições de viabilidade de `d_i`. Nos poços com modelo não vazio, `U_i<min(q_i)` pelos domínios públicos. Logo `clip(d_i,0,q_i)=max(0,d_i)`. Com `c_i=max(0,d_i)` e binário `a_i`, a formulação é:

```text
d_i ≤ U_i a_i                 d_i ≥ L_i(1−a_i)
c_i ≤ U_i a_i                 c_i ≥ d_i
c_i ≤ d_i−L_i(1−a_i)         c_i ≥ 0
r_i = q_i−c_i
```

Os limites `realized_bounds` não são impostos. As demais igualdades e restrições mantêm o significado público original.

## Camada de resposta e objetivo

```text
FOPT = 501555.5938340376 + Σ_i β_i (r_i−80)/20 − 167.73716538798362 · PWL_Z2(Z)
FWIT = 2159936.0100392425 + 71980.73309472566 · Z
maximize FOPT
FWIT ≤ epsilon_FWIT
```

Os `β_i` são lidos do JSON público, não transcritos no código. `PWL_Z2` usa os nós e valores públicos. `WBHP=420 bar` é apenas validação física externa; não há restrição WBHP. `solver_gap` é a lacuna relativa MILP devolvida pelo HiGHS via `scipy.optimize.milp`; gap zero certifica o MILP formulado, não um ótimo físico do reservatório.

## Execução

```bash
python3 solve.py --epsilon 1943993.810755 --output resultado.json
```

O programa grava `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, nesta extensão, `regimes`. Em inviabilidade ou erro, campos sem solução são `null`; erros de construção/solver geram `status=error` ou `solver_error` e mensagem `error`.
