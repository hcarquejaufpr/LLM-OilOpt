# Formulação MILP pública P2 v3

Fonte única dos dados: `shared/problema_p2_public.json`. Todas as taxas e valores PWL são lidos desse arquivo em tempo de execução. O problema maximiza `FOPT` com `FWIT <= epsilon_FWIT`.

## Variáveis e domínio

Para cada poço `i`, `q_i` é a vazão solicitada e `r_i` é a realizada. `q_1=79.5`; para `i=2,...,8`, valem exatamente os intervalos em `decision_variables.domains`. A capacidade original é `sum_i q_i <= 636`. Defina `Q=(sum_i q_i-600)/20`, `own_i=(q_i-80)/20`, `R=sum_i r_i` e `Z=(R-600)/20`.

Para cada poço, `d_i` é a expressão de `layer1_deficit_models`: intercepto mais os termos `own` e `Q` existentes. Para `INJECT3`, acrescentam-se `own2*PWL(own_3)` e `Q2*PWL(Q)`, com os coeficientes e tabelas públicos. Coeficientes ausentes valem zero. `u_i=max(d_i,0)`, `t_i=min(u_i,q_i)` e `r_i=q_i-t_i`. Assim `r_i=q_i-clip(d_i,0,q_i)`.

## Interpolação exata

Para cada tabela `PWL`, seja `x_j,v_j` o nó e valor públicos, `lambda_j` os pesos não negativos e `s_k` o binário do segmento `k` entre os nós `k` e `k+1`:

```text
sum_j lambda_j = 1                 sum_k s_k = 1
x = sum_j x_j lambda_j             f = sum_j v_j lambda_j
lambda_j <= s_(j-1) + s_j          (s inexistente = 0)
```

Um único segmento é ativo. Portanto somente seus dois extremos podem ter peso positivo, e `f` é a interpolação linear entre os valores públicos. As equações também limitam o argumento ao domínio dos nós; não há extrapolação. Aplicam-se separadamente a `own2_INJECT3`, `Q2` e `Z2`. Nenhum quadrático substitui essas tabelas.

## Clipping exato

Os intervalos `deficit_bounds` fornecem `L_i,U_i` e o domínio original de `q_i` fornece `a_i,b_i`. Use `M_i^- = max(0,-L_i)`, `M_i^+=max(0,U_i)` e `M_i^c=max(0,M_i^+-a_i)`. Com binários `h_i,c_i`, as restrições são:

```text
0 <= u_i <= M_i^+
u_i >= d_i
u_i <= d_i + M_i^- (1-h_i)
u_i <= M_i^+ h_i

0 <= t_i <= min(M_i^+,b_i)
t_i <= u_i                  t_i <= q_i
t_i >= u_i - M_i^c (1-c_i)
t_i >= q_i - b_i c_i
```

As primeiras quatro relações impõem `u_i=max(d_i,0)`. As demais impõem `t_i=min(u_i,q_i)`. Os limites `deficit_bounds` entram somente no cálculo dos Big-M e nos limites das variáveis auxiliares; não se impõe limite direto sobre `d_i`. `realized_bounds` não aparece como restrição nem como limite de variável.

## Função objetivo e limite de FWIT

Com `f_Z2=PWL_Z2(Z)` e os coeficientes públicos da segunda camada:

```text
FOPT = intercept_FOPT + sum_i beta_ri (r_i-80)/20 + beta_Z2 f_Z2
FWIT = intercept_FWIT + beta_Z Z
maximize FOPT
FWIT <= epsilon_FWIT
```

O solver minimiza `-FOPT`, que é a mesma otimização. O gap retornado é o gap relativo certificado pelo HiGHS para este MILP.

## Extensão experimental pública

Para `i` em `INJECT6`, `INJECT7`, `INJECT8`, `y_i` é binário. Com domínio original `[a_i,b_i]` e limiar `T=90`:

```text
q_i <= T + (b_i-T)y_i
q_i >= a_i + (T-a_i)y_i
sum_i y_i <= 2
sum_i q_i <= 300
```

`y_i=0` permite `q_i<=90`; `y_i=1` exige `q_i>=90`. A igualdade `q_i=90` pertence a ambos os regimes. A saída inclui `regimes` para esses três poços.

`WBHP=420 bar` é validação física externa e não participa do MILP. O certificado de ótimo refere-se exclusivamente a esta formulação matemática pública.
