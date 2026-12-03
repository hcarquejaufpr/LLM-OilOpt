# Formulação MILP exata da instância pública P2 v3

Fonte única da instância: `shared/problema_p2_public.json`. O parâmetro de cada execução é `epsilon_FWIT`. A formulação abaixo preserva os valores tabulados e a interpolação linear entre nós; não avalia quadráticas no lugar das funções PWL.

## Variáveis e funções

Para os oito poços, `q_i` é a vazão solicitada, `d_i` o déficit, `u_i=max(d_i,0)`, `c_i=min(u_i,q_i)` e `r_i=q_i-c_i`. A vazão total realizada é `R=sum_i r_i`. Defina `Q=(sum_i q_i-600)/20`, `own_i=(q_i-80)/20`, `Z=(R-600)/20` e `real_i=(r_i-80)/20`.

Os déficits são exatamente as expressões de `layer1_deficit_models`. Os campos `own2` e `Q2` em `INJECT3` significam, respectivamente, os **valores interpolados** das tabelas públicas `own2_INJECT3` e `Q2`. Os demais termos são afins. Os modelos vazios têm déficit zero. A definição implementada para cada poço é `r_i=q_i-clip(d_i,0,q_i)`.

`FOPT = 501555.5938340376 + sum_i beta_i real_i - 167.73716538798362 PWL_Z2(Z)`, com cada `beta_i` lido da fonte. `FWIT = 2159936.0100392425 + 71980.73309472566 Z`. O objetivo é maximizar FOPT, sujeito a `FWIT <= epsilon_FWIT`.

## Interpolação linear exata

Para cada tabela pública com nós `(x_j,v_j)`, há uma binária `s_j` e pesos não negativos `a_j,b_j` por segmento consecutivo. Impõem-se `sum_j s_j=1`, `a_j+b_j=s_j`, `x=sum_j(x_j a_j+x_{j+1} b_j)` e `v=sum_j(v_j a_j+v_{j+1} b_j)`. Assim um único segmento fornece uma combinação convexa dos seus dois extremos. A construção representa exatamente o gráfico interpolado e impede extrapolação. É aplicada separadamente a `own2_INJECT3`, `Q2` e `Z2`.

## Clipping exato

Para cada poço, seja `[L_i,U_i]` um intervalo conservador para `d_i` derivado apenas para calcular constantes Big-M, com margem externa de `1e-6` sobre `deficit_bounds` publicados. Usa-se `L=min(0,L_i)`, `U=max(0,U_i)`, uma binária `p_i` e:

```
u_i >= d_i
u_i >= 0
u_i <= d_i - L(1-p_i)
u_i <= U p_i
```

Essas relações dão `u_i=max(d_i,0)`. Para `c_i=min(u_i,q_i)`, com `q_i` em `[qmin_i,qmax_i]`, usa-se uma binária `t_i` e:

```
c_i <= u_i
c_i <= q_i
c_i >= u_i - max(0,U-qmin_i)(1-t_i)
c_i >= q_i - qmax_i t_i
r_i = q_i - c_i
```

Se `t_i=1`, então `c_i=u_i`; se `t_i=0`, então `c_i=q_i`. As desigualdades superiores tornam válida somente a alternativa correspondente ao menor valor. Os intervalos `deficit_bounds` não são restrições sobre `d_i`; `realized_bounds` não são restrições sobre `r_i`. Nenhuma dessas duas variáveis recebe limites artificiais no modelo.

## Conjunto viável público e extensão experimental

`q_INJECT1=79.5`; cada outro `q_i` respeita seu domínio publicado; `sum_i q_i<=636`. A extensão experimental pública restringe INJECT6, INJECT7 e INJECT8: para cada um, `y_i` binário, `q_i<=90+(qmax_i-90)y_i` e `q_i>=qmin_i+(90-qmin_i)y_i`. Logo, ambos os valores de `y_i` são possíveis quando `q_i=90`. Também se impõe `sum_i y_i<=2` e `q_6+q_7+q_8<=300`. Não há qualquer outra restrição, incluindo WBHP.

O MILP tem 230 variáveis, das quais 74 binárias, e 149 linhas lineares. A implementação usa `scipy.optimize.milp` (HiGHS); o gap é solicitado em `1e-9` e o valor efetivo é registrado na saída. A solução numérica é reavaliada diretamente a partir das tabelas públicas antes de ser entregue.
