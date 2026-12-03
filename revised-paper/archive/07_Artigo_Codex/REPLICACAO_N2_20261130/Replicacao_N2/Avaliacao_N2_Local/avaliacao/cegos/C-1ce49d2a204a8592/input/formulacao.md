# Formulação MILP do problema P2 público

## Variáveis e conjunto viável

Para cada poço `i`, `q_i` é a taxa solicitada e `r_i` a taxa realizada. `q_1 = 79,5`; `q_2,...,q_8` têm exatamente os intervalos de `decision_variables.domains`. Impõe-se `Σ_i q_i ≤ 636`. A função de déficit `d_i` é a especificada em `layer1_deficit_models`, com `Q=(Σq_i−600)/20` e `own_i=(q_i−80)/20`. Os três valores PWL usam exclusivamente os nós e valores públicos. Define-se `r_i=q_i−clip(d_i,0,q_i)`, `R=Σr_i`, `Z=(R−600)/20` e `real_i=(r_i−80)/20`.

A extensão experimental, presente no JSON público, acrescenta variáveis binárias `y_i` para INJECT6–8, limite `Σ y_i ≤ 2` e `q_6+q_7+q_8 ≤ 300`. Para cada um desses poços, com limites originais `l_i,h_i` e limiar `T=90`, as duas desigualdades são `q_i ≤ T+(h_i−T)y_i` e `q_i ≥ l_i+(T−l_i)y_i`. Assim, `y_i=0` permite `q_i≤90`, `y_i=1` permite `q_i≥90`, e ambos permitem igualdade.

## Interpolação linear exata

Para cada função tabulada com nós `(x_j,v_j)`, há uma binária `b_j` e uma fração contínua `t_j` por segmento `j`. As restrições são `Σ_j b_j=1`, `0≤t_j≤b_j`, `x=Σ_j[x_j b_j+(x_{j+1}−x_j)t_j]` e `v=Σ_j[v_j b_j+(v_{j+1}−v_j)t_j]`. Isso representa exatamente a união dos segmentos lineares fechados, sem extrapolação. Aplica-se a `own2_INJECT3`, `Q2` e `Z2`; seus nomes históricos não significam que se avaliam quadrados analíticos. Os intervalos de nós cobrem os argumentos viáveis. Não há restrições adicionais de domínio impostas aos déficits ou às taxas realizadas.

## Clipping e constantes Big-M

Os limites auxiliares públicos de déficit satisfazem `U_i < min(q_i)` para todo poço com déficit não nulo. Portanto, em todo ponto do domínio público, `clip(d_i,0,q_i)=max(d_i,0)`. Para `L_i≤d_i≤U_i`, introduzimos `u_i=max(d_i,0)` e binária `a_i`, com `u_i≥d_i`, `u_i≥0`, `u_i≤d_i−L_i(1−a_i)` e `u_i≤U_i a_i`. As constantes `L_i,U_i` vêm de `deficit_bounds` e servem apenas para essa disjunção válida. Não se impõe `L_i≤d_i≤U_i` como restrição de viabilidade. Para modelos de déficit vazios, `r_i=q_i`. Os limites em `realized_bounds` também não são impostos.

## Objetivo e parâmetro

`FOPT = β_0 + Σ_i β_i (r_i−80)/20 + β_Z2 PWL_Z2(Z)` e `FWIT = γ_0 + γ_Z Z`, com os coeficientes públicos. O MILP maximiza `FOPT` sujeito a `FWIT≤epsilon_FWIT`. O arquivo `solve.py` monta este modelo a cada execução e usa SciPy/HiGHS com tolerância relativa de gap `1e−9`; isso é precisão numérica do solver, enquanto a formulação é linear inteira mista exata. `solver_gap` reporta o gap obtido. Se não houver ótimo certificado, o comando registra o status e a mensagem no arquivo de saída e termina com erro, sem inventar uma solução.

WBHP é validação física externa e não integra este MILP. Não foi usado OPM nem referência privada.
