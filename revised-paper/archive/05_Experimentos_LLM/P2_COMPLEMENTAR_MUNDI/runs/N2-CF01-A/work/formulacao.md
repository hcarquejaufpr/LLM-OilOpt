# Formulação MILP exata do problema P2 público

Fonte única de dados: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). O parâmetro de execução é `epsilon_FWIT = ε`. Maximiza-se `FOPT` sujeito a `FWIT ≤ ε`.

## Variáveis e equações públicas

Para cada poço `i`, `q_i` é a vazão solicitada e `r_i` é a realizada. Fixa-se `q_INJECT1 = 79.5`; as demais `q_i` pertencem aos intervalos públicos. Impõe-se `Σ_i q_i ≤ 636`.

`Q = (Σ_i q_i − 600)/20`, `own_i = (q_i − 80)/20`, `Z = (Σ_i r_i − 600)/20` e `real_i = (r_i − 80)/20`. Cada déficit `d_i` é exatamente a combinação dos atributos fornecidos em `layer1_deficit_models`. Os atributos denominados `own2` e `Q2` são as interpolações lineares públicas, e não quadrados contínuos. Coeficientes não especificados são zero.

`c_i = clip(d_i, 0, q_i)` e `r_i = q_i − c_i`. As funções finais são

`FOPT = 501555.5938340376 + Σ_i β_i real_i − 167.73716538798362 PWL_Z2(Z)`

e

`FWIT = 2159936.0100392425 + 71980.73309472566 Z`,

com os oito `β_i` de `layer2.FOPT.coefficients`. O valor de `R` no resultado é `Σ_i r_i`.

## Grafo exato de cada interpolação

Para os nós consecutivos públicos `(x_s,v_s)`, usa-se um binário `z_s` e uma fração contínua `t_s` por segmento:

- `Σ_s z_s = 1`, `0 ≤ t_s ≤ z_s`;
- `x = Σ_s [x_s z_s + (x_{s+1} − x_s)t_s]`;
- `v = Σ_s [v_s z_s + (v_{s+1} − v_s)t_s]`.

Aplica-se esse grafo a `own2_INJECT3`, `Q2` e `Z2`. O segmento escolhido contém o argumento, com interpolação linear exata. Nós compartilhados podem selecionar qualquer segmento adjacente. Não há extrapolação.

## Recorte exato dos déficits

Os limites públicos auxiliares `L_i,U_i` de `deficit_bounds` servem apenas para escolher constantes Big-M válidas. Para os cinco poços com déficit variável, um binário `b_i` e as desigualdades abaixo modelam `c_i=max(d_i,0)`:

- `c_i ≥ 0`, `c_i ≥ d_i`;
- `c_i ≤ d_i − L_i(1−b_i)`;
- `c_i ≤ U_i b_i`.

Nos demais poços, `d_i=c_i=0`. Para todo poço, o limite fornecido `U_i` é inferior à menor vazão solicitada permitida para esse poço. Portanto, `max(d_i,0) ≤ q_i` em todo ponto viável e `max(d_i,0) = clip(d_i,0,q_i)`. Essa simplificação preserva a definição de vazão realizada. Não se impõem limites auxiliares a `d_i` ou `r_i`; `realized_bounds` também não são restrições.

## Extensão experimental

A extensão existe no arquivo público e é aplicada. Para `i ∈ {INJECT6, INJECT7, INJECT8}`, cria-se `y_i ∈ {0,1}`. Sendo `[l_i,u_i]` o domínio público e `T=90`:

- `q_i ≤ T + (u_i−T)y_i`;
- `q_i ≥ l_i + (T−l_i)y_i`;
- `Σ_i y_i ≤ 2` e `q_INJECT6 + q_INJECT7 + q_INJECT8 ≤ 300`.

Assim, `y_i=0` permite `q_i≤90` e `y_i=1` permite `q_i≥90`; ambas as escolhas permitem igualdade. Os domínios originais permanecem. `WBHP` é somente validação externa e não entra no MILP.

## Implementação e evidência

`solve.py` constrói essas linhas lineares e resolve com `scipy.optimize.milp`/HiGHS. `model.json` contém todas as variáveis, linhas e coeficientes, com `epsilon_FWIT` como lado direito simbólico da linha `epsilon_limit`. `evidence.json` registra as cinco execuções públicas, uma sondagem inviável e verificações independentes dos valores pelas funções do arquivo público. `solver_gap` é a lacuna relativa reportada pelo HiGHS; resultados numéricos estão sujeitos às tolerâncias do solucionador.

Uso: `python3 solve.py --epsilon VALUE --output FILE`. O JSON de saída contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, quando há solução da extensão experimental, `regimes`.
