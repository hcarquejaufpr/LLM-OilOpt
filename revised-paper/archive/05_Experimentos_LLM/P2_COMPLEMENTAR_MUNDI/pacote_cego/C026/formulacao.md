# Formulação MILP exata do problema público P2

Fonte dos dados: `shared/problema_p2_public.json`. O arquivo `model.json` contém as 147 variáveis e 97 linhas lineares geradas por `solve.py`, com o limite de FWIT identificado como parâmetro. A implementação usa `scipy.optimize.milp` (HiGHS) para maximizar FOPT por minimização de `-FOPT`.

## Variáveis e conjunto viável

Para os oito poços, `q_i` é a vazão solicitada e `r_i` é a realizada. Impõem-se somente `q_1=79.5`, os intervalos públicos de `q_2,...,q_8`, `Σ_i q_i≤636`, `FWIT≤epsilon_FWIT` e as definições funcionais abaixo. Se a chave `experimental_extension` estiver presente, suas restrições também são aplicadas. Não há restrições de WBHP. Os campos `deficit_bounds` e `realized_bounds` não são adicionados como restrições de viabilidade.

Defina `Q=(Σ_i q_i−600)/20`, `own_i=(q_i−80)/20`, `R=Σ_i r_i` e `Z=(R−600)/20`. O déficit de cada poço é exatamente a soma dos termos presentes em `layer1_deficit_models`: intercepto, coeficiente de `own_i`, coeficiente de `Q`, e, para INJECT3, os termos de interpolação `own2_INJECT3(own_3)` e `Q2(Q)`. Modelos vazios têm déficit zero. A relação realizada é `r_i=q_i−clip(d_i,0,q_i)`.

Para cada déficit não nulo, os limites públicos válidos são `L_i≤d_i≤U_i`, usados **somente** na escolha dos coeficientes Big M. Em todos esses poços, `U_i` é estritamente menor que o limite inferior público de `q_i`. Portanto, em todo o conjunto viável, `clip(d_i,0,q_i)=max(d_i,0)`. Com `c_i=max(d_i,0)` e binária `a_i`, a formulação é

```text
c_i ≥ 0,       c_i ≥ d_i,
c_i ≤ d_i − L_i(1−a_i),
c_i ≤ U_i a_i,                a_i ∈ {0,1},
r_i = q_i − c_i.
```

Essas inequações representam o gráfico da função exatamente para os limites válidos fornecidos. Para os modelos vazios, `r_i=q_i` diretamente.

## Interpolação linear exata

Cada tabela pública `own2_INJECT3`, `Q2` e `Z2` possui nós `x_j` e valores `v_j`. Para cada segmento entre nós consecutivos, crie binária `b_j` e posição local contínua `t_j`:

```text
Σ_j b_j = 1,                 b_j ∈ {0,1},
0 ≤ t_j ≤ b_j,
x = Σ_j [x_j b_j + (x_{j+1}−x_j)t_j],
y = Σ_j [v_j b_j + (v_{j+1}−v_j)t_j].
```

Assim `(x,y)` pertence a exatamente um segmento linear da tabela. Os pontos de extremidade comuns podem usar qualquer dos dois segmentos adjacentes sem alterar `y`. Não há extrapolação, aproximação quadrática ou restrição adicional. Os domínios públicos de `q`, a capacidade e os limites válidos de déficit colocam os argumentos das tabelas dentro de seus nós extremos.

## Funções de saída e objetivo

Se `z2` é o valor interpolado da tabela pública `Z2` em `Z`, então

```text
FOPT = β_0 + Σ_{i=1}^8 β_i (r_i−80)/20 + β_Z2 z2,
FWIT = γ_0 + γ_Z Z,
maximizar FOPT sujeito a FWIT ≤ epsilon_FWIT.
```

Todos os coeficientes `β` e `γ` são lidos diretamente de `layer2`; os valores das três tabelas são lidos diretamente de `pwl_functions`. A saída reavalia as funções públicas no `q` encontrado, conferindo os `r_i` contra a solução MILP, e inclui `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT` e `solver_gap`. Quando o problema é inviável, `status` é `infeasible` e os campos de solução são `null`.

Se a extensão experimental estiver presente, `regime_w=0` impõe `q_w≤threshold` e `regime_w=1` impõe `q_w≥threshold`, com as duas implicações codificadas pelos limites do domínio de `q_w`. Aplicam-se também a cardinalidade máxima e a capacidade de grupo públicas; `regimes` é incluído na saída.

## Execução e verificação

```bash
python3 solve.py --epsilon 1943993.810755 --output solution.json
python3 B/[PROVENANCE_MASKED].py
```

O primeiro comando grava um JSON de solução. O teste público executa os cinco valores de epsilon e verifica domínios, capacidade, clipping, interpolação, funções de saída e limite FWIT. O registro do ciclo vermelho/verde e o rastreamento [PROVENANCE_MASKED]–[PROVENANCE_MASKED] estão em `evidence.json`.
