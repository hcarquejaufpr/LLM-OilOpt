# Formulação MILP do problema público P2

Fonte única: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). A implementação em `solve.py` lê esse arquivo a cada execução. O parâmetro da execução é `epsilon_FWIT`.

## Variáveis e conjunto viável

Para os oito poços, `q_i` é a vazão solicitada, `d_i` o déficit, `c_i` o déficit recortado e `r_i` a vazão realizada. `q_1=79.5`; `q_2,...,q_8` pertencem exatamente aos respectivos intervalos públicos. Impõe-se `sum_i q_i <= 636`, `r_i=q_i-c_i` e `FWIT<=epsilon_FWIT`.

A extensão experimental presente no JSON também é imposta. Para `i` em {INJECT6, INJECT7, INJECT8}, a variável binária `y_i` satisfaz

```
q_i <= 90 + (upper_i-90)y_i
q_i >= lower_i + (90-lower_i)y_i
sum_i y_i <= 2
q_6+q_7+q_8 <= 300
```

Assim, `y_i=0` admite `q_i<=90`, `y_i=1` admite `q_i>=90`, e as duas escolhas admitem igualdade. Nenhuma restrição física adicional é introduzida.

## Funções públicas

As variáveis auxiliares obedecem a `Q=(sum_i q_i-600)/20`, `own_i=(q_i-80)/20`, `R=sum_i r_i`, `Z=(R-600)/20` e `real_i=(r_i-80)/20`. Para cada poço, o déficit é a soma exata dos coeficientes presentes em `layer1_deficit_models`, aplicados a `1`, `own_i`, `Q` e, no INJECT3, aos valores das funções PWL `own2_INJECT3(own_3)` e `Q2(Q)`. Chaves ausentes contribuem zero.

Para uma função PWL com nós públicos `(x_j,v_j)`, a representação usa pesos contínuos `lambda_j>=0` e binárias de segmento `b_k`:

```
sum_j lambda_j = 1
sum_k b_k = 1
x = sum_j x_j lambda_j
v = sum_j v_j lambda_j
lambda_j <= b_(j-1) + b_j
```

Nos extremos, somente o segmento existente aparece. Logo somente dois nós adjacentes podem ter peso positivo: `v` é a interpolação linear exata no segmento selecionado. A mesma construção representa `own2_INJECT3`, `Q2` e `Z2`. Não há extrapolação nem substituição pelos quadráticos sugeridos pelos nomes.

O recorte `c_i=clip(d_i,0,q_i)` é exato. Os limites auxiliares públicos `L_i,U_i` são válidos sobre todo o domínio e satisfazem `U_i<min(q_i)` para cada poço. Portanto, o recorte superior em `q_i` nunca é ativo e `c_i=max(d_i,0)`. Com binária `a_i`, a formulação é

```
c_i >= 0
c_i >= d_i
c_i <= U_i a_i
c_i <= d_i - L_i(1-a_i)
```

Os limites de déficit são usados somente como constantes Big-M nessa disjunção. `deficit_bounds` e `realized_bounds` não são adicionados como restrições de viabilidade.

Por fim,

```
FOPT = intercept_F + sum_i beta_i (r_i-80)/20 + beta_Z2 Z2(Z)
FWIT = intercept_W + beta_Z Z
maximize FOPT
```

Todos os coeficientes e nós vêm do JSON público. O limite WBHP=420 bar permanece exclusivamente para validação física externa. O `solver_gap` informa o limite relativo do MILP formulado; ele não certifica um ótimo físico do reservatório.

## Execução

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com estado, parâmetro, vazões solicitadas e realizadas, `R`, `FOPT`, `FWIT`, `solver_gap` e, para esta versão experimental, `regimes`. Requer Python 3, NumPy e SciPy com HiGHS MILP. Um problema inviável ou erro do solver encerra com erro, sem fabricar uma solução.
