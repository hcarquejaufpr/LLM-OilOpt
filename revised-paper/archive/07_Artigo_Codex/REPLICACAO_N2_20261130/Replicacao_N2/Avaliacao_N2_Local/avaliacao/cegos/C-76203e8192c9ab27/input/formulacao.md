# Formulação MILP do problema público P2 v3

Fonte única dos parâmetros: `shared/problema_p2_public.json`. A função objetivo é maximizar FOPT para o valor informado de `epsilon_FWIT`. A extensão experimental de regimes presente no arquivo público está incluída.

## Variáveis e funções

Para cada poço `i`, `q_i` é a vazão solicitada e `r_i` a realizada. `q_1=79.5`; as demais `q_i` respeitam exatamente os domínios publicados. Definem-se `Q=(Σq_i−600)/20`, `own_3=(q_3−80)/20`, `Z=(Σr_i−600)/20` e `real_i=(r_i−80)/20`. Impõe-se `Σq_i≤636`.

Cada função PWL pública é representada por seus segmentos consecutivos `s`. Para os nós `(a_s,v_s)` e `(a_{s+1},v_{s+1})`, usam-se `b_s∈{0,1}` e `0≤t_s≤b_s`, com `Σ_s b_s=1`, `x=Σ_s[a_s b_s+(a_{s+1}−a_s)t_s]` e `PWL(x)=Σ_s[v_s b_s+(v_{s+1}−v_s)t_s]`. Isso representa o gráfico completo da interpolação linear, inclusive os nós, sem extrapolação. Aplica-se separadamente a `own2_INJECT3`, `Q2` e `Z2`. Os valores publicados da PWL são usados literalmente; nenhum quadrado analítico os substitui.

O déficit `d_i` é a expressão afim publicada em `Q`, `own_i`, `PWL(own_3)`, `PWL(Q)` e intercepto. Coeficientes ausentes valem zero. Para poços de déficit identicamente zero, `r_i=q_i`. Para os outros, `c_i=clip(d_i,0,q_i)` e `r_i=q_i−c_i`.

## Clipping exato

Três binárias `l_i,m_i,h_i` somam 1 e ativam, respectivamente, os ramos `d_i≤0, c_i=0`; `0≤d_i≤q_i, c_i=d_i`; e `d_i≥q_i, c_i=q_i`. Também valem `0≤c_i≤q_i`. Todas essas implicações são lineares por Big-M. Para `q_i∈[L_q,U_q]` e o intervalo auxiliar publicado `d_i∈[L_d,U_d]`, os M usados são os máximos não negativos das diferenças relevantes: `U_d`, `−L_d`, `U_d−L_q`, `U_q−L_d` e `U_q`. O código explicita cada desigualdade. Os intervalos de déficit calibram Big-M; **não são adicionados como limites de variável ou restrições de viabilidade**. Os limites auxiliares publicados de `r_i` também não são impostos. A igualdade nos pontos de troca admite mais de uma binária, mas mantém o mesmo `c_i` e o mesmo conjunto factível projetado em `(q,r)`.

## Objetivo e restrições

`FOPT=β₀+Σ_i β_i real_i+β_Z2 PWL(Z)` e `FWIT=γ₀+γ_Z Z`, com os coeficientes públicos. Maximiza-se FOPT sujeito a `FWIT≤epsilon_FWIT`. A variável `Z2` é o valor da PWL pública, não `Z²` calculado analiticamente.

Na extensão experimental, para `i∈{6,7,8}`, `y_i∈{0,1}` satisfaz `q_i≤90+(U_i−90)y_i` e `q_i≥L_i+(90−L_i)y_i`. Assim `y_i=0` permite `q_i≤90` e `y_i=1` permite `q_i≥90`; ambos são possíveis em 90. Ainda se impõem `Σ_{i=6}^8 q_i≤300` e `Σ_{i=6}^8 y_i≤2`. Todos os domínios originais permanecem. WBHP é apenas validação física externa e não entra no MILP.

## Execução

`python3 solve.py --epsilon VALUE --output FILE` usa `scipy.optimize.milp` (HiGHS). `status=optimal` identifica término com prova pelo solver dentro de suas tolerâncias numéricas; `solver_gap` expõe o gap relativo reportado. O arquivo de saída é escrito também para estados sem solução, com campos de solução nulos e código de saída 2. O modelo é matematicamente exato para as funções PWL e o clipping especificados; os valores numéricos obedecem às tolerâncias de ponto flutuante do solver.
