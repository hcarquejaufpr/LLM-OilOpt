# Formulação MILP do problema público P2

Fonte única: `shared/problema_p2_public.json`. A solução maximiza o FOPT do modelo reduzido formulado; `solver_gap` é o gap do MILP, sem interpretação de ótimo físico.

## Variáveis e domínio

Para cada poço, `q_i` é a vazão solicitada e `r_i` a realizada. `q_1 = 79,5`; os demais limites são os intervalos de `decision_variables.domains`. Impõe-se `Σ_i q_i ≤ 636`. As variáveis auxiliares `Q=(Σq_i−600)/20`, `Z=(Σr_i−600)/20` e `own_3=(q_3−80)/20` são definidas por igualdades.

## Funções PWL exatas

As três tabelas públicas `own2_INJECT3`, `Q2` e `Z2` representam interpolação **linear** entre nós consecutivos, sem extrapolação. Para uma tabela com nós `(x_j,v_j)`, cada segmento `j` tem binária `b_j` e fração contínua `t_j`:

```
Σ_j b_j = 1;  b_j ∈ {0,1};  0 ≤ t_j ≤ b_j
x = Σ_j [x_j b_j + (x_{j+1}−x_j)t_j]
v = Σ_j [v_j b_j + (v_{j+1}−v_j)t_j]
```

O único segmento ativo determina o ponto e o valor por interpolação. Nós comuns permitem qualquer segmento adjacente, com o mesmo valor. Não se substitui nenhuma tabela por um polinômio quadrático.

## Camada 1 e clipping

O déficit de cada poço é exatamente a soma dos termos publicados, com `own_i=(q_i−80)/20`. Para `INJECT3`, os termos `own2` e `Q2` usam os gráficos PWL acima. Termos ausentes têm coeficiente zero. A definição pública é `r_i=q_i−clip(d_i,0,q_i)`.

Os limites superiores auxiliares publicados para `d_i` são, em todos os poços, estritamente menores que o limite inferior de `q_i` correspondente (inclusive os poços de déficit zero). Portanto, em todo ponto permitido pelos domínios, `clip(d_i,0,q_i)=max(d_i,0)`. Esta é uma simplificação algébrica exata do gráfico público, sem remover ponto factível. Os intervalos `deficit_bounds` são usados somente como constantes válidas na linearização, nunca como linhas `d_i ≥ L_i` ou `d_i ≤ U_i` de viabilidade.

Para cada déficit não nulo, `a_i=max(d_i,0)` é expresso por uma binária `h_i` e os limites válidos `L_i≤d_i≤U_i`:

```
a_i ≥ 0;  a_i ≥ d_i
a_i ≤ d_i − L_i(1−h_i)
a_i ≤ U_i h_i
h_i ∈ {0,1};  r_i = q_i − a_i
```

Para déficit identicamente zero, `a_i=0`. Os `realized_bounds` não são impostos.

## Camada 2, otimização e extensão

`FOPT = intercept_F + Σ_i β_i(r_i−80)/20 + β_Z2·PWL_Z2(Z)` e `FWIT = intercept_W + β_Z·Z`, com os coeficientes públicos. O objetivo é `max FOPT` sujeito a `FWIT ≤ epsilon_FWIT`.

Na extensão experimental pública, para `i∈{INJECT6,INJECT7,INJECT8}`, `y_i∈{0,1}` escolhe o regime. Com domínio `[l_i,u_i]` e limiar `T=90`, as linhas `q_i≤T+(u_i−T)y_i` e `q_i≥l_i+(T−l_i)y_i` representam exatamente `y_i=0 ⇒ q_i≤90` e `y_i=1 ⇒ q_i≥90`; ambos admitem igualdade. Também se impõe `Σ_i y_i≤2` e `Σ_i q_i≤300` nesse trio. Os domínios originais continuam vigentes.

`WBHP=420 bar` é apenas validação física externa e não entra no MILP. O programa não executa OPM nem usa referência privada.

## Contrato e verificação

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, nesta versão pública com extensão, `regimes`. O teste comportamental `B/public_tdd.py` recalcula os déficits, interpoladores, objetivos e restrições a partir do JSON público. `evidence.json` registra o ciclo red/green e os resultados.
