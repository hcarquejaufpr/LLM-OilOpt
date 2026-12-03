# P2 — especificacao consolidada de otimizacao

Data: 2026-10-22

Status: especificacao tecnica integrada; arquitetura congelada metodologicamente, sem resolucao do MILP e sem validacao fisica E4 nesta rodada.

## 1. Escopo congelado

A frente de expansao de surrogates esta encerrada. RSM/RBF permanecem como historico diagnostico. Nao adicionar RBF refinada, Kriging, Gaussian Process, rede neural ou nova familia sem decisao explicita de Henrique.

Fluxo vigente:

```text
OPM Flow -> Camada 1 requested -> realized_mean -> Camada 2 FOPT/FWIT
         -> PWL/SOS2 -> MILP epsilon-constraint -> politicas -> validacao OPM
         -> problema congelado -> experimento natural x SDD+LLM+TDD
```

A Camada 2 mais recente controla esta proposta. O documento antigo de representacao direta `quadratico_7d` e preservado como historico e nao deve ser misturado silenciosamente com a cascata de duas camadas.

## 2. Variaveis de decisao e dominio

Para `i in {2,3,4,5,6,7,8}`:

- `q_i`: vazao solicitada, variavel de decisao;
- `q_1 = 79.5` Sm3/d, fixo;
- `Q = sum_i q_i`, vazao total solicitada;
- `r_i`: vazao media realizada prevista pela Camada 1;
- `R = sum_i r_i`, vazao total realizada prevista.

Dominios congelados de `q_i`:

- `q_2, q_4, q_5 in [34.5, 79.5]`;
- `q_3 in [59.5, 140.25]`;
- `q_6 in [59.5, 118.35]`;
- `q_7 in [59.5, 147.0]`;
- `q_8 in [59.5, 112.5]`;
- `Q <= 636` Sm3/d.

A restricao WBHP = 420 bar permanece validacao fisica externa e nao entra no MILP.

## 3. Modelo reduzido proposto

### 3.1 Camada 1

A Camada 1 usa as familias ja registradas em `P2_CAMADA1_MODELOS.json` e nao sera recalibrada nesta etapa:

- INJECT2, INJECT4 e INJECT5: deficit zero, portanto `r_i = q_i`;
- INJECT1: `total_linear` em `Q`;
- INJECT3: `own_total_quadratic` em `q_3` e `Q`;
- INJECT6, INJECT7 e INJECT8: `own_total_linear` em `q_i` e `Q`.

A forma geral e:

```text
pred_deficit_i = a_i0 + a_i1 * own_i + a_i2 * Qn
                 + a_i3 * own_i^2 + a_i4 * Qn^2
r_i = q_i - clip(pred_deficit_i, 0, q_i)
```

com `own_i=(q_i-80)/20` e `Qn=(Q-600)/20`; os termos inexistentes tem coeficiente zero.

O truncamento fisico deve ser representado explicitamente no MILP com variaveis auxiliares e binarias de regime, garantindo:

```text
0 <= r_i <= q_i
```

### 3.2 Camada 2 FOPT

Usar a familia registrada como selecionada no modelo mais recente:

```text
FOPT_hat = 501555.5938340376
           -14719.837617462217*r1
           +235.1707114443161*r2
           +1599.6347095184774*r3
           +318.9085949158334*r4
           +570.0842702497193*r5
           +1606.473270241966*r6
           +1703.0746679149643*r7
           +1783.656679566027*r8
           -167.73716538798362*Rnorm^2
```

Aqui `r_i` representa a feature normalizada `(realized_i-80)/20`, conforme `camada2_reservoir.py`, e `Rnorm=(R-600)/20`.

### 3.3 Camada 2 FWIT

Usar a familia `total_real_linear`:

```text
FWIT_hat = 2159936.0100392425 + 71980.73309472566*Rnorm
```

A mesma variavel `R` usada em FOPT deve alimentar FWIT. Nao criar uma previsao independente de vazao total para cada resposta.

## 4. Representacao PWL/SOS2

A representacao deve seguir a cascata, e nao a antiga aproximacao direta por contribuicoes univariadas.

1. `Q` e `R` sao variaveis lineares.
2. `own_i`, `Qn` e `Rnorm` sao transformacoes lineares.
3. `own_i^2` e `Qn^2` da Camada 1 recebem aproximacoes PWL/SOS2 deterministicas.
4. `Rnorm^2` da Camada 2 recebe uma unica aproximacao PWL/SOS2 global.
5. O mesmo `Rnorm` e os mesmos pesos PWL alimentam FOPT e FWIT.
6. O truncamento `clip` da Camada 1 usa disjuncao/big-M ou formulacao equivalente auditada; SOS2 sozinho nao representa o max/min.

Os nos devem conter exatamente os limites do dominio. O espacamento maximo de 10 Sm3/d e aceitavel como regra inicial documentada, mas o erro da malha deve ser calculado a partir dos coeficientes da Camada 1/Camada 2, sem confundir erro PWL com erro fisico do surrogate.

O dominio analitico auditado de `R` e `398.298219875970 <= R <= 636` Sm3/d. Ele foi derivado por limites intervalares dos deficits refit-51 da Camada 1, com `R <= Q <= 636`; e conservador por nao explorar correlacoes entre pocos. Logo, `Z=(R-600)/20` esta em `[-10.0850890062, 1.8]`. Nao usar resultados E4 para escolher ou refinar a malha.

Para interpolacao linear de `x^2`, o limite por intervalo e `h^2/4`: `own_INJECT3^2` tem erro maximo normalizado `0.0503129823`, `Q^2` `0.0596913740` e `Z^2` `0.0613087416`. A contribuicao isolada maxima do termo `Z^2` para FOPT e aproximadamente `10.284 Sm3`.

## 5. Problema MILP epsilon-constraint

Para cada orcamento de FWIT `epsilon` pre-especificado:

```text
max FOPT_hat
```

sujeito a:

```text
FWIT_hat <= epsilon
q_i_min <= q_i <= q_i_max
q_1 = 79.5
sum_i q_i <= 636
r_i = Camada 1 PWL/SOS2 com regimes fisicos
0 <= r_i <= q_i
R = sum_i r_i
restricoes de convexidade e adjacencia SOS2
restricoes de dominio de todas as malhas
```

Os candidatos de `epsilon` estao registrados no JSON e devem permanecer pre-especificados antes de abrir resultados E4. A grade candidata usa `R` alvo de `420, 480, 540, 600 e 636 Sm3/d`, correspondendo a `epsilon` FWIT de `1512109.412187, 1728051.611471, 1943993.810755, 2159936.010039 e 2289501.329610 m3`. O objetivo sempre e `FOPT_final` previsto pelo modelo reduzido; FWIT e restricao, nao objetivo secundario oculto.

## 6. Criterios minimos de fidelidade fisica

Antes de considerar o problema pronto para o experimento LLM, devem ser demonstrados, usando artefatos ja existentes ou uma validacao autorizada:

- coerencia da Camada 1 no dominio inteiro, inclusive regimes de truncamento;
- coerencia entre `R=sum(r_i)` e a previsao de FWIT;
- separacao numerica entre erro OPM-surrogate, erro surrogate-PWL e erro OPM-politica MILP;
- ausencia de extrapolacao fora dos dominios;
- estabilidade e finitude de todas as politicas geradas;
- comparacao de pelo menos uma politica base e politicas de trade-off;
- ausencia de ganho fisico declarado apenas por diferenca do surrogate.

Os resultados existentes sao suficientes para encerrar a busca de familias, mas nao para declarar a politica MILP validada. Em particular, o FWIT end-to-end registrado em `P2_CAMADA2_MODELOS.json` (`12234.978 m3`) diverge do valor reportado em documentos de avaliacao anteriores (`5361 m3`) e precisa ser reconciliado.

## 7. Condicao de congelamento

O problema sera considerado congelado somente quando Henrique aprovar explicitamente:

1. a Camada 2 vigente e seus coeficientes;
2. a interpretacao das features normalizadas;
3. a formulacao PWL/SOS2, incluindo regimes de truncamento;
4. os domínios de `q_i` e `R`;
5. os valores de `epsilon`;
6. os criterios de fidelidade e as politicas de verificacao;
7. os hashes dos dados, modelos, codigo e artefatos;
8. o protocolo para validacao OPM das politicas antes do experimento LLM.

Ate esse gate, nao abrir E4, nao iniciar o experimento LLM e nao declarar surrogate final aprovado.

## 8. Dados e decisoes ainda faltantes

- reconciliacao do FWIT end-to-end;
- especificacao formal e auditada da PWL da Camada 1;
- limites analiticos de `R` e valores big-M;
- erro PWL calculado para FOPT e FWIT;
- lista e orcamentos `epsilon`;
- criterios quantitativos de preservacao da ordenacao entre politicas;
- validacao OPM autorizada das politicas MILP;
- aprovacao explicita de Henrique para congelamento.

## 9. Estado da frente de surrogate

A busca por novas familias esta encerrada. O candidato a congelamento e:

```text
Camada 1 selecionada -> FOPT linear_8d_plus_total2
                         FWIT total_real_linear
                         -> PWL/SOS2 -> MILP epsilon-constraint
```

Isso e uma proposta de integracao, nao uma declaracao de suficiencia final. Nenhuma nova simulacao, E4 ou experimento foi executado para produzir este documento.
