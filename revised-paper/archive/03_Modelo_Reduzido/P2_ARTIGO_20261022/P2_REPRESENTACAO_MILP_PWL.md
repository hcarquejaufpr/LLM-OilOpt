# Representação MILP-PWL do surrogate quadrático P2

Data: 22/10/2026.

## Motivo

A seleção pré-E2 escolheu, para **FOPT** e **FWIT**, a família `quadratico_7d`.

Isso define o melhor **surrogate físico** entre as quatro famílias congeladas, mas uma função quadrática contínua não é, por si só, uma formulação MILP-PWL/SOS2.

Para preservar o escopo do artigo, o surrogate quadrático será convertido **deterministicamente** em PWL antes da construção do MILP.

O arquivo `P2_SURROGATES_CONGELADOS.json` permanece intacto como registro da seleção física. Este documento congela apenas sua representação MILP.

## Domínio congelado

- INJECT2: [34,5; 79,5] Sm³/d
- INJECT3: [59,5; 140,25] Sm³/d
- INJECT4: [34,5; 79,5] Sm³/d
- INJECT5: [34,5; 79,5] Sm³/d
- INJECT6: [59,5; 118,35] Sm³/d
- INJECT7: [59,5; 147,0] Sm³/d
- INJECT8: [59,5; 112,5] Sm³/d

INJECT1 permanece fixo em 79,5 Sm³/d.

## Regra de discretização PWL

Para cada variável, construir nós desde o limite inferior até o superior com **espaçamento máximo de 10 Sm³/d**, incluindo exatamente os dois limites do domínio.

Regra algorítmica:

1. primeiro nó = limite inferior;
2. adicionar 10 Sm³/d enquanto o próximo nó permanecer abaixo do limite superior;
3. último nó = limite superior.

Exemplos:

- INJECT2/4/5: 34,5; 44,5; 54,5; 64,5; 74,5; 79,5
- INJECT6: 59,5; 69,5; 79,5; 89,5; 99,5; 109,5; 118,35
- demais poços seguem a mesma regra até seus limites.

Em cada nó, o valor de FOPT/FWIT será calculado diretamente pela função quadrática congelada, sem novo ajuste.

## Formulação SOS2

Para cada poço i e nó k:

- variável contínua lambda(i,k) >= 0;
- soma_k lambda(i,k) = 1;
- q_i = soma_k q(i,k) * lambda(i,k);
- contribuição de FOPT = soma_k FOPT(i,k) * lambda(i,k);
- contribuição de FWIT = soma_k FWIT(i,k) * lambda(i,k);
- lambda(i,k) deve obedecer adjacência SOS2.

A mesma decisão q_i e os mesmos pesos lambda(i,k) são usados simultaneamente nas expressões de FOPT e FWIT.

Não haverá uma discretização independente para cada resposta.

## Erro adicional de linearização

Para uma função quadrática em z=(q-70)/20, a interpolação linear em um intervalo de largura Δq tem erro máximo analítico:

|erro|max = |a| * (Δq/20)^2 / 4

onde a é o coeficiente quadrático da variável.

Com espaçamento máximo de 10 Sm³/d, um limite conservador somando os máximos por variável é aproximadamente:

- FOPT: <= 67 m³;
- FWIT: <= 721 m³.

Esses limites são da aproximação PWL do surrogate quadrático, não do erro físico surrogate × OPM.

Eles são menores que os RMSE LOO atuais:

- FOPT quadrático: 182,067 m³;
- FWIT quadrático: 1.994,346 m³.

Assim, a discretização proposta adiciona erro controlado, menor que a incerteza de validação cruzada do próprio surrogate.

## Separação de erros

No P2 deverão ser reportadas três camadas distintas:

1. erro físico: OPM versus surrogate quadrático;
2. erro de representação: surrogate quadrático versus PWL/SOS2;
3. erro total: OPM versus política prevista pelo MILP-PWL.

Não combinar essas três grandezas em uma única métrica sem identificação.

## Regra de congelamento

A malha de nós não poderá ser refinada ou alterada usando resultados P2-E2.

Se o surrogate quadrático falhar no teste reservado, o problema é do surrogate físico e não deverá ser corrigido por alteração da malha PWL.

Se o surrogate passar E2, esta discretização será usada na construção do ground truth MILP P2.

## Consequência metodológica

O P2 permanece:

**OPM → surrogate quadrático aditivo validado → discretização PWL determinística → MILP/SOS2.**

A escolha da família física e a escolha da representação matemática permanecem separadas e auditáveis.
