# Formulação MILP pública P2

Fonte única dos coeficientes e nós: `shared/problema_p2_public.json`. O programa `solve.py` lê esse arquivo a cada execução. O parâmetro é `epsilon_FWIT` e o objetivo é maximizar `FOPT`.

## Variáveis e domínios

Para os oito poços, `q_i` é a vazão solicitada, `d_i` é o déficit, `c_i` é o déficit recortado e `r_i` é a vazão realizada. `q_1=79.5`; os demais limites de `q_i` são exatamente os domínios públicos. Vale `sum(q_i) <= 636`. Definem-se `Q=(sum(q_i)-600)/20`, `own_i=(q_i-80)/20`, `R=sum(r_i)` e `Z=(R-600)/20`.

Os modelos de déficit são, com os coeficientes públicos:

`d_i = intercept_i + beta_own,i own_i + beta_Q,i Q + beta_own2,i PWL_own2(own_3) + beta_Q2,i PWL_Q2(Q)`.

Os dois últimos termos existem somente para `INJECT3`. Modelos vazios têm déficit zero. A definição pública é `r_i=q_i-clip(d_i,0,q_i)`. Para cada poço, o limite superior público válido de `d_i` é estritamente menor que o limite inferior de `q_i` (por exemplo, o maior limite de déficit é 5.8892, enquanto o menor limite de vazão é 34.5). Portanto, `clip(d_i,0,q_i)=max(d_i,0)` em todo o domínio admissível, inclusive se `d_i` for negativo. Isso elimina apenas um ramo impossível da função de recorte; não altera o conjunto viável. Os limites auxiliares de déficit e vazão realizada não são adicionados como restrições independentes.

Para déficit não identicamente nulo, seja `[L_i,U_i]` o intervalo auxiliar público e `b_i` binária. A representação exata de `c_i=max(d_i,0)` é:

```
c_i >= d_i
c_i >= 0
c_i <= U_i b_i
c_i <= d_i - L_i (1-b_i)
r_i = q_i - c_i
```

Esses limites aparecem somente como constantes Big-M nas implicações do recorte. Para os modelos vazios, `c_i=0`.

## Interpolação linear por trechos

Para cada função pública `own2_INJECT3`, `Q2` e `Z2`, com nós `(x_j,v_j)` ordenados, introduzem-se binárias de segmento `s_j` e frações `t_j`:

```
sum_j s_j = 1
0 <= t_j <= s_j
x = sum_j [x_j s_j + (x_{j+1}-x_j)t_j]
v = sum_j [v_j s_j + (v_{j+1}-v_j)t_j]
```

Assim, um único segmento fechado fica ativo. Nos nós compartilhados, qualquer dos dois segmentos adjacentes dá o mesmo valor. Os valores tabulados são interpolados literalmente; não se avalia uma parábola. Não há extrapolação. Os domínios tabulados de `Q` e `own_3` coincidem com seus extremos derivados dos domínios públicos. Uma minimização auxiliar de `R`, com todas as equações anteriores ao grafo de `Z2`, obteve `R_min=419.3975066833919` (`Z_min=-9.030124665830405`), acima do primeiro nó de `Z2` (`-10.085089006201`). Além disso, `R<=sum(q)<=636` dá `Z<=1.8`, o último nó. Portanto, o grafo de `Z2` cobre todo o intervalo admissível de `Z`.

## Camada 2, ε e regimes

Com os coeficientes públicos, `FOPT=intercept_F + sum_i beta_i (r_i-80)/20 + beta_Z2 PWL_Z2(Z)` e `FWIT=intercept_W + beta_Z Z`. Impõe-se `FWIT<=epsilon_FWIT`; maximiza-se `FOPT`.

Na extensão experimental pública, `y_i` é binária para `INJECT6`, `INJECT7` e `INJECT8`, com limiar `T=90`. Para o domínio `[l_i,u_i]`, usam-se `q_i<=T+(u_i-T)y_i` e `q_i>=l_i+(T-l_i)y_i`. Também valem `sum(y_i)<=2` e `q_6+q_7+q_8<=300`. Em `q_i=90`, ambos os regimes são permitidos. Esses são os únicos acréscimos ao conjunto viável original. WBHP é apenas validação física externa e não integra o MILP.

## Implementação e saída

`python3 solve.py --epsilon VALUE --output FILE` constrói a matriz esparsa e resolve com `scipy.optimize.milp` (HiGHS). O programa exige término ótimo; falhas do solver são erros explícitos. A saída JSON contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, nesta especificação experimental, `regimes`. `solver_gap` é o gap relativo MIP informado pelo solver. A tolerância solicitada ao solver é `1e-9`; trata-se de solução numérica de um MILP de representação matemática exata, sujeita às tolerâncias usuais do solver.
