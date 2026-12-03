# Formulação MILP pública P2

Fonte única: shared/problema_p2_public.json, esquema p2-public-problem-v3-semantic-closed. O modelo maximiza FOPT para o parâmetro epsilon_FWIT. A extensão experimental presente no JSON é aplicada.

## Conjunto viável e funções

q_i é a vazão solicitada e r_i a realizada. Fixamos q_1 = 79,5; os demais q_i obedecem exatamente aos domínios públicos. Impomos sum(q_i) <= 636. Definimos:

    Q      = (sum(q_i) - 600) / 20
    own_i  = (q_i - 80) / 20
    Z      = (sum(r_i) - 600) / 20
    real_i = (r_i - 80) / 20

Cada deficit_i usa os coeficientes de layer1_deficit_models. INJECT3 também usa as interpolações públicas own2_INJECT3(own_3) e Q2(Q). Para modelos vazios, deficit_i = 0 e r_i = q_i.

A definição pública é r_i = q_i - clip(deficit_i, 0, q_i). Para INJECT1, 3, 6, 7 e 8, o limite superior auxiliar do déficit é estritamente menor que o menor q_i do respectivo domínio: 2,2434 < 79,5; 3,8416 < 59,5; 5,5830 < 59,5; 5,1448 < 59,5; 5,8892 < 59,5. Logo, clip(deficit_i, 0, q_i) = max(deficit_i, 0) em todo o domínio viável. Essa identidade permite representar o clipping completo sem impor uma restrição nova ao déficit.

Para L_i = max(deficit_i, 0), usamos b_i binária, Mmenos_i = max(0, -limite_inferior_i) e Mmais_i = max(0, limite_superior_i):

    L_i >= deficit_i
    L_i >= 0
    L_i - deficit_i + Mmenos_i * b_i <= Mmenos_i
    L_i - Mmais_i * b_i <= 0
    r_i = q_i - L_i

Se b_i = 0, L_i = 0 e deficit_i <= 0. Se b_i = 1, L_i = deficit_i e deficit_i >= 0. Os deficit_bounds servem somente aos Big-M; não são restrições do modelo. realized_bounds também não são impostos.

## Gráficos PWL exatos

Para cada gráfico own2_INJECT3, Q2 e Z2, sejam (x_j, v_j) os nós públicos consecutivos. Para cada segmento j, criamos s_j binária e t_j contínua:

    sum_j s_j = 1
    0 <= t_j <= s_j
    argumento = sum_j [x_j*s_j + (x_(j+1)-x_j)*t_j]
    valor     = sum_j [v_j*s_j + (v_(j+1)-v_j)*t_j]

Essa formulação representa exatamente a união dos segmentos lineares, inclusive os nós compartilhados, sem extrapolação. Nenhuma função PWL é substituída por uma quadrática. own_3 varia de -1,025 a 3,0125 e Q varia de -8,95 a 1,8, iguais aos extremos dos respectivos gráficos. O gráfico Z2 cobre a faixa realizável de Z; seu extremo inferior foi construído a partir dos limites auxiliares de r_i, e o superior decorre de r_i <= q_i e sum(q_i) <= 636. Os limites auxiliares não são acrescentados ao modelo.

## Objetivo, parâmetro e regimes

Com os coeficientes públicos de layer2:

    maximizar FOPT = intercepto_FOPT + sum_i beta_i * real_i
                      + beta_Z2 * PWL_Z2(Z)
    FWIT = intercepto_FWIT + beta_Z * Z <= epsilon_FWIT

O valor de epsilon_FWIT vem de --epsilon, sem mudar a formulação entre políticas.

Na extensão experimental, para i em {6, 7, 8}, y_i é binária, T = 90 e [l_i, u_i] é o domínio original:

    q_i <= T + (u_i - T) * y_i
    q_i >= l_i + (T - l_i) * y_i
    y_6 + y_7 + y_8 <= 2
    q_6 + q_7 + q_8 <= 300

Assim y_i = 0 implica q_i <= 90; y_i = 1 implica q_i >= 90. Em q_i = 90, ambos os regimes são permitidos.

solve.py monta o MILP e usa SciPy/HiGHS. solver_gap é o gap relativo MIP informado pelo solver. O ótimo global certificado se refere ao MILP formulado, não ao reservatório físico. WBHP permanece validação física externa e não é restrição do MILP.
