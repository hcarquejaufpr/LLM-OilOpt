# Formulação MILP do problema P2 público

Fonte única: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). A implementação lê esse arquivo em tempo de execução. As taxas `q_i` são as solicitadas, `r_i` as realizadas, `R=Σ_i r_i`, e o horizonte é o parâmetro público de 3600 dias. A função objetivo já está expressa em FOPT no arquivo; não se aplica multiplicador adicional de horizonte.

## Variáveis e restrições originais

`q_1=79.5`; para `i=2,…,8`, `q_i` pertence ao intervalo público da respectiva variável. Impõe-se `Σ_i q_i≤636`. Definem-se `Q=(Σ_i q_i−600)/20`, `own_3=(q_3−80)/20`, `Z=(R−600)/20` e `real_i=(r_i−80)/20`.

Os déficits `d_i` são as expressões públicas de `layer1_deficit_models`, substituindo `own2` e `Q2` pelos valores de suas interpolações lineares. Os coeficientes omitidos valem zero. Para cada poço, `r_i=q_i−clip(d_i,0,q_i)`. A função objetivo maximiza

`FOPT=501555.5938340376+Σ_i β_i real_i−167.73716538798362 PWL_Z2(Z)`,

com todos os `β_i` lidos diretamente de `layer2.FOPT.coefficients`. A restrição de política é `FWIT=2159936.0100392425+71980.73309472566 Z≤epsilon_FWIT`. A implementação usa diretamente a forma linear equivalente `71980.73309472566 Z≤epsilon_FWIT−2159936.0100392425` e escala o objetivo por 1000, sem mudar os ótimos.

## Interpolação exata por segmentos

Para cada lista pública de nós `(x_k,v_k)`, criam-se pesos contínuos `λ_k≥0` e binárias de segmento `s_j`. Impõem-se `Σ_k λ_k=1`, `Σ_j s_j=1`, `λ_k≤s_{k−1}+s_k` (omitindo índices inexistentes), `x=Σ_k x_k λ_k` e `v=Σ_k v_k λ_k`. Assim, apenas os dois nós de um segmento consecutivo podem ter peso positivo, e `v` é exatamente a interpolação linear publicada. Isso se aplica a `own2_INJECT3`, `Q2` e `Z2`. Não se usa função quadrática nem extrapolação.

## Corte exato do déficit

Os limites públicos de déficit servem somente para Big-M. Seus máximos são menores que o menor `q_i` dos respectivos poços; portanto `clip(d_i,0,q_i)=max(d_i,0)` em todo o domínio público. Para `L_i≤d_i≤U_i`, `c_i=max(d_i,0)` é representado por `c_i≥0`, `c_i≥d_i`, `c_i≤d_i+M_i^−(1−b_i)`, `c_i≤M_i^+b_i`, com `b_i∈{0,1}`, `M_i^−=max(0,−L_i)+10⁻⁸` e `M_i^+=max(0,U_i)+10⁻⁸`. Para déficits identicamente nulos, `c_i=0`. Finalmente `r_i=q_i−c_i`. Nenhum limite de `deficit_bounds` ou `realized_bounds` é imposto como restrição de viabilidade.

## Extensão experimental pública

Para `i∈{6,7,8}`, a binária `y_i` indica regime. Com domínio público `[l_i,u_i]`, usam-se `q_i≤90+(u_i−90)y_i` e `q_i≥l_i+(90−l_i)y_i`. Em `q_i=90`, ambos os valores de `y_i` são possíveis. Impõem-se `Σ_{i=6}^8 y_i≤2` e `q_6+q_7+q_8≤300`. Esses são exatamente os requisitos de `experimental_extension`; não representam validação física. WBHP=420 bar é somente referência para validação externa, sem restrição MILP.

## Certificação e interpretação

`solve.py` usa `scipy.optimize.milp` (HiGHS), informa o status e o gap relativo retornado pelo solver, e recalcula FOPT, FWIT e os resíduos a partir das taxas para auditoria. “Ótimo” se refere ao MILP formulado com as interpolações públicas e tolerâncias numéricas do solver, não ao ótimo físico global de um reservatório. A interface é `python3 solve.py --epsilon VALUE --output FILE`; resultados inviáveis e erros também são gravados em JSON e retornam código de saída diferente de zero.
