# Formulação MILP exata do problema público P2

Fonte única: `shared/problema_p2_public.json` (esquema v3). Os índices seguem a ordem `INJECT1` a `INJECT8`. O horizonte de 3600 dias já está incorporado aos coeficientes públicos; nenhuma multiplicação adicional é feita.

## Variáveis e conjunto viável

`q_i` é a vazão solicitada e `r_i` a realizada. Fixamos `q_1=79.5`, aplicamos os intervalos públicos a `q_2,...,q_8` e `Σq_i≤636`. Definimos `Q=(Σq_i−600)/20` e `own_i=(q_i−80)/20`. Para cada poço, `d_i` é exatamente a expressão de `layer1_deficit_models`; entradas ausentes têm coeficiente zero. Em particular,

`d_3 = a_3 + b_3 own_3 + c_3 Q + e_3 PWL_own2(own_3) + f_3 PWL_Q2(Q)`.

Definimos `c_i=clip(d_i,0,q_i)` e `r_i=q_i−c_i`. Os limites auxiliares públicos certificam `max(0,U_i)<min(q_i)` em cada poço. Logo, **para todas as decisões admissíveis**, `clip(d_i,0,q_i)=max(d_i,0)`. Esta simplificação algébrica mantém a função completa, sem impor limites adicionais a `d_i`, `c_i` ou `r_i`.

Para `L_i≤d_i≤U_i` válido e `s_i∈{0,1}`, a representação de `c_i=max(d_i,0)` é:

```
c_i ≥ d_i                 c_i ≥ 0
c_i ≤ d_i + M_i⁻(1−s_i)  c_i ≤ M_i⁺ s_i
M_i⁻ = max(0,−L_i)       M_i⁺ = max(0,U_i)
```

Os limites `L_i,U_i` são usados **somente como constantes Big-M**, sem linhas que os imponham ao modelo. Nos poços cujo modelo de déficit é identicamente zero, `c_i=0`.

## Interpolação linear exata

Para cada tabela pública `own2_INJECT3`, `Q2`, `Z2`, e cada segmento consecutivo `j` com extremos `(x_j,v_j),(x_{j+1},v_{j+1})`, usamos binária `a_j` e fração `t_j`:

```
Σ_j a_j = 1,             0 ≤ t_j ≤ a_j
x = Σ_j [x_j a_j + (x_{j+1}−x_j)t_j]
v = Σ_j [v_j a_j + (v_{j+1}−v_j)t_j]
```

Assim `(x,v)` está exatamente no gráfico da interpolação linear, inclusive nos nós compartilhados. Não há quadráticas nem extrapolação. Os intervalos públicos de `q` e capacidade dão `Q∈[−8.95,1.8]` e `own_3∈[−1.025,3.0125]`, exatamente os extremos das respectivas tabelas. Os limites auxiliares válidos de `r` certificam `Z=(Σr_i−600)/20` dentro da tabela `Z2`; esses limites não são restrições do MILP.

## Funções de saída e objetivo

`R=Σr_i`, `Z=(R−600)/20`, `real_i=(r_i−80)/20`. As funções são

```
FOPT = α + Σ_i β_i real_i + γ PWL_Z2(Z)
FWIT = δ + η Z
```

com todos os coeficientes lidos de `layer2`. Maximizamos `FOPT` sujeito a `FWIT≤epsilon_FWIT`. Na implementação, a função objetivo omite a constante e é dividida por 1000; a desigualdade FWIT subtrai sua constante. Essas transformações não mudam o conjunto viável ou os ótimos. O `FOPT` e `FWIT` reportados são recalculados nas unidades públicas.

## Extensão experimental

Como `experimental_extension` está presente, para `i∈{6,7,8}` usamos `y_i∈{0,1}` e limiar `T=90`:

```
q_i ≤ T + (u_i−T)y_i
q_i ≥ l_i + (T−l_i)y_i
Σ_i y_i ≤ 2
q_6+q_7+q_8 ≤ 300
```

Em `q_i=T`, ambos os valores de `y_i` são permitidos. Os intervalos originais continuam válidos. WBHP é apenas validação externa no documento público e não entra no MILP.

## Implementação e verificação

`solve.py` constrói as linhas lineares e resolve o MILP com `scipy.optimize.milp`/HiGHS. `model.json` registra a estrutura e `evidence.json` rastreia [PROVENANCE_MASKED]–[PROVENANCE_MASKED] e os resultados do ciclo vermelho/verde de `B/[PROVENANCE_MASKED].py`. O contrato é `python3 solve.py --epsilon VALUE --output FILE`; para solução ótima, `solver_gap` é o gap relativo reportado pelo solver.
