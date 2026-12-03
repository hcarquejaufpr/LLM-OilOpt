# Formulação MILP P2 pública

Fonte única dos parâmetros: `shared/problema_p2_public.json` (schema `p2-public-problem-v3-semantic-closed`). O script lê esse arquivo a cada execução. Maximiza-se `FOPT` com `FWIT <= epsilon_FWIT` e todas as restrições da extensão experimental pública.

## Variáveis e funções

Para cada poço, `q_i` é a vazão solicitada e `r_i` a realizada. `q_1=79.5`; os outros `q_i` obedecem aos intervalos públicos; `sum(q_i)<=636`. Definem-se `Q=(sum(q_i)-600)/20`, `own_i=(q_i-80)/20`, `R=sum(r_i)` e `Z=(R-600)/20`.

O déficit `d_i` é exatamente a função pública da camada 1. Termos ausentes têm coeficiente zero. Em `INJECT3`, `own2` e `Q2` são as funções interpoladas nos respectivos nós públicos. `r_i=q_i-clip(d_i,0,q_i)`. A camada 2 é

`FOPT = intercept_F + sum_i beta_i (r_i-80)/20 + beta_Z2 PWL_Z2(Z)`

`FWIT = intercept_W + beta_Z Z`.

As três funções PWL usam os pares de nós e valores fornecidos, inclusive suas casas decimais. Não há extrapolação nem substituição por funções quadráticas.

## Grafo exato de cada PWL

Para segmentos `j=0,...,n-2`, introduzem-se `b_j` binário e `t_j` contínuo. Impõem-se `sum_j b_j=1`, `0<=t_j<=b_j`,

`x = sum_j [x_j b_j + (x_(j+1)-x_j)t_j]`,

`PWL(x) = sum_j [v_j b_j + (v_(j+1)-v_j)t_j]`.

Isso representa exatamente a união dos segmentos lineares fechados. Em um nó compartilhado, qualquer dos dois segmentos adjacentes pode ficar ativo, com o mesmo valor da função.

## Clipping exato

Os limites auxiliares públicos `L_i<=d_i<=U_i` servem apenas para obter os coeficientes Big-M. Em todos os poços, `U_i` é estritamente menor que o menor `q_i` do domínio público. Assim, em todo ponto viável, `clip(d_i,0,q_i)=max(d_i,0)`. Para `c_i=max(d_i,0)` e `h_i` binário, usam-se

`c_i>=0`, `c_i>=d_i`, `c_i<=d_i-L_i(1-h_i)`, `c_i<=U_i h_i`, `r_i=q_i-c_i`.

Essas desigualdades escolhem exatamente um dos dois ramos. Os intervalos `deficit_bounds` e `realized_bounds` não são impostos como restrições independentes. Para modelos de déficit vazios, `d_i=0` e `r_i=q_i` diretamente.

## Extensão experimental

Para `i` em `INJECT6`, `INJECT7`, `INJECT8`, a variável binária `y_i` satisfaz

`q_i <= 90+(ub_i-90)y_i`, `q_i >= lb_i+(90-lb_i)y_i`.

Também se impõem `sum_i y_i<=2` e `q_6+q_7+q_8<=300`. Os domínios originais de `q_i` continuam ativos. Em `q_i=90`, os dois valores de `y_i` são possíveis, como na semântica pública.

## Escopo e execução

Nenhuma restrição de WBHP é adicionada: o limite de 420 bar pertence à validação física externa. A solução global certificada pelo solver é do MILP formulado, sem implicação de ótimo físico global. Execute `python3 solve.py --epsilon VALUE --output FILE`. O JSON de saída contém status, epsilon, vazões, `R`, `FOPT`, `FWIT`, gap e os regimes experimentais. Status não ótimo retorna código de processo 1 e preserva um JSON com o resultado do solver.
