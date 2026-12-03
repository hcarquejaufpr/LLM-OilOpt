# Formulação MILP do problema P2 público v3

Fonte única: `shared/problema_p2_public.json`. O modelo maximiza `FOPT` para o valor informado de `epsilon_FWIT`. Todas as taxas estão nas unidades do arquivo público. A extensão experimental de regimes está presente no arquivo e, portanto, integra esta formulação.

## Variáveis e funções

Para cada poço `i`, `q_i` é a taxa solicitada e `r_i` a realizada. `q_1=79.5`; para `i=2,...,8`, `q_i` pertence ao intervalo contínuo publicado. Define-se

- `Q=(Σ_i q_i−600)/20`, `own_i=(q_i−80)/20`;
- `Z=(Σ_i r_i−600)/20`, `real_i=(r_i−80)/20`;
- `d_i` exatamente pela expressão `layer1_deficit_models` publicada, substituindo `own2` e `Q2` pelas funções PWL publicadas;
- `c_i=clip(d_i,0,q_i)=min(max(d_i,0),q_i)` e `r_i=q_i−c_i`.

O arquivo público especifica `FOPT = intercept + Σ_i beta_i real_i + beta_Z2 PWL_Z2(Z)` e `FWIT = intercept + beta_Z Z`, com todos os coeficientes preservados literalmente em `solve.py` por leitura do JSON. A função objetivo é `max FOPT`.

## Gráfico PWL exato

Para cada uma das três funções `own2_INJECT3`, `Q2` e `Z2`, com nós `(x_j,v_j)`, cria-se uma binária `b_j` e uma variável contínua `t_j` por segmento consecutivo. Impõe-se `Σ_j b_j=1`, `0≤t_j≤b_j`, `x=Σ_j[x_j b_j+(x_{j+1}−x_j)t_j]` e `v=Σ_j[v_j b_j+(v_{j+1}−v_j)t_j]`. Assim, `(x,v)` pertence exatamente ao gráfico interpolado por segmentos, incluindo os nós; não há extrapolação nem substituição quadrática. Os intervalos dos nós cobrem os argumentos viáveis, inclusive os extremos publicados.

## Clipping exato

Para cada poço, três binárias `l_i,m_i,h_i` somam 1. As implicações são:

- `l_i=1`: `d_i≤0` e `c_i=0`;
- `m_i=1`: `0≤d_i≤q_i` e `c_i=d_i`;
- `h_i=1`: `d_i≥q_i` e `c_i=q_i`.

As implicações são linearizadas por Big-M válidos. Os limites auxiliares `deficit_bounds` entram **somente no cálculo dos M**; `realized_bounds` não são impostos. O limite `0≤c_i≤max(q_i)`, usado na linearização, decorre da própria definição de clipping. Nenhuma desigualdade independente é imposta a `d_i` ou `r_i`. As três regiões se sobrepõem corretamente nas igualdades `d_i=0` e `d_i=q_i`.

## Restrições públicas

`Σ_i q_i≤636` e `FWIT≤epsilon_FWIT`. Para `i∈{INJECT6,INJECT7,INJECT8}`, `y_i∈{0,1}` representa o regime. Usando os limites originais `L_i,U_i` e o limiar 90, impõe-se `q_i≤90+(U_i−90)y_i` e `q_i≥L_i+(90−L_i)y_i`. Logo, em `y_i=0`, `q_i≤90`; em `y_i=1`, `q_i≥90`. Ambos são admissíveis se `q_i=90`. Ainda, `Σ_i y_i≤2` e `Σ_i q_i≤300` nesses três poços. Não se inclui WBHP, que é validação física externa.

## Implementação e certificado numérico

`solve.py` monta o MILP esparso e chama SciPy/HiGHS. O arquivo de saída contém os campos pedidos e, quando há solução, uma verificação independente por avaliação direta das três interpolações, dos déficits, do clipping e das funções de saída. `solver_gap` é o gap relativo reportado pelo solver; zero certifica o ótimo global do MILP formulado dentro das tolerâncias numéricas do solver, sem afirmar ótimo físico do reservatório. `model.json` registra todas as variáveis e linhas do MILP parametrizado, com `epsilon_FWIT` identificado pela linha correspondente. `evidence.json` contém as cinco execuções para os candidatos públicos e os respectivos resíduos.

Uso: `python3 solve.py --epsilon VALUE --output FILE`.
