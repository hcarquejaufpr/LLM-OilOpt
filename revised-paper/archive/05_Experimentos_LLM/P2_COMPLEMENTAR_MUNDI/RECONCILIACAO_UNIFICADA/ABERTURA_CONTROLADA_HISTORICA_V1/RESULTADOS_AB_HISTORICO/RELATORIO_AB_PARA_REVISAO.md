# Comparação A × B — análise complementar posterior pelo procedimento original

Abertura limitada autorizada por Henrique em 29/11/2026. Foram reutilizados os 16 julgamentos originais N0 e os 64 julgamentos retrospectivos N1/N2. Nenhum candidato, avaliador, solver, LLM ou OPM foi executado; houve somente junção de arquivos e cálculos estatísticos. Os protocolos, os 5 FAIL/59 PENDING principais e os demais avaliadores foram preservados.

A = linguagem natural. B = pacote estruturado SDD/LLM/TDD. O resultado aqui mede aprovação pelo procedimento histórico, com adaptações C26–C29 para N2; não substitui o resultado da revisão rigorosa principal nem comprova correção matemática global.

## M1 — taxas e McNemar exato bilateral

| Nível | Pares | A: PASS/n (%) | B: PASS/n (%) | B−A (p.p.) | Apenas A PASS | Apenas B PASS | McNemar p |
|---|---:|---:|---:|---:|---:|---:|---:|
| N0 | 8 | 7/8 (87,50%) | 8/8 (100,00%) | 12,50 | 0 | 1 | 1,0000 |
| N1 | 16 | 12/16 (75,00%) | 10/16 (62,50%) | -12,50 | 6 | 4 | 0,7539 |
| N2 | 16 | 8/16 (50,00%) | 12/16 (75,00%) | 25,00 | 2 | 6 | 0,2891 |

Tabela pareada completa:

| Nível | Ambos PASS | Só A PASS | Só B PASS | Ambos FAIL | Total discordante |
|---|---:|---:|---:|---:|---:|
| N0 | 7 | 0 | 1 | 0 | 1 |
| N1 | 6 | 6 | 4 | 0 | 10 |
| N2 | 6 | 2 | 6 | 2 | 8 |

Não há diferença estatisticamente significativa entre A e B em nenhum nível pelos testes exploratórios reportados. Isso não demonstra equivalência. A direção observada não é uniforme: B tem maior taxa em N0/N2; A tem maior taxa em N1. Não há suporte para uma afirmação geral de superioridade de uma condição. Os p são brutos, conforme plano, com múltiplos contrastes e caráter posterior explicitados.

## Alteração da diferença A × B com a complexidade

| Contraste N1→N2 | Variação observada |
|---|---:|
| A: 75%→50% | −25,0 p.p. |
| B: 62,5%→75% | +12,5 p.p. |
| Mudança da diferença B−A: −12,5→+25,0 p.p. | +37,5 p.p. |
| Permutação exploratória bilateral da diferença entre níveis | p=0,238 |

A mudança favorece B descritivamente no contraste N2−N1, mas a interação não é estatisticamente conclusiva. Foram usadas 99.999 reamostragens, semente 20261128 e SciPy 1.16.3. A permutação é sobre diferenças pareadas B−A e supõe intercambiabilidade entre níveis sob a hipótese nula; o intercalamento das sessões não garante essa suposição. Não interpretar o valor como teste causal exato de dificuldade nem comparar um p significativo com outro não significativo para provar interação.

N2 apresenta incremento específico de regimes/capacidade, não uma escala universal de dificuldade. O aumento de n em relação a N0 amplia a informação potencial, mas não é causa por si de mudança de desempenho. N0×N1 é comparação histórica sujeita a diferenças de modelo/ambiente, época, prompts e testes públicos.

## Efeito de teto

Em N0, B atinge 8/8 e há apenas uma discordância, limitando fortemente a inferência. Em N1/N2, nenhuma condição atinge 100% em M1; há 10 e 8 pares discordantes, respectivamente. Isso reduz a saturação descritiva desse indicador, mas a informação adicional ainda não demonstra vantagem consistente. A resolução de uma sessão é 12,5 p.p. em N0 e 6,25 p.p. em N1/N2.

O indicador público/interface, em contraste, satura em 16/16 para ambas as condições em N1 e para B em N2. Não confundir ausência de teto em M1 com ausência de teto em todos os instrumentos.

## M2–M4: resultados reutilizados e indisponibilidade

| Nível / condição | M2 formal: cinco políticas | M3: sessões completas | M4 ranking e trade-off, entre avaliadas |
|---|---|---|---|
| N0 / A | 7/8 | 7/8 | Ambos 7/7; uma não avaliada |
| N0 / B | 8/8 | 8/8 | Ambos 8/8 |
| N1 / A e B | Indisponível | Indisponível | Indisponível |
| N2 / A e B | Indisponível | Indisponível | Indisponível |

N0 M2: uma discordância, McNemar p=1,0000. O registro 0/5 do caso histórico incompleto é uma sentinela ligada à falha de serialização/avaliação; não prova cinco falhas independentes. Preservam-se os resultados congelados e a ressalva.

M3 N0: mediana do erro absoluto médio FOPT, A≈6,11×10⁻⁹ e B≈6,16×10⁻⁹ Sm³; para FWIT, ambas≈4,17×10⁻⁷ Sm³. Nos sete pares completos, os testes de sinais originais deram p=1,0000 (erro FOPT), 0,21875 (FWIT), 0,625 (q) e 0,6875 (r), sem direção consistente de vantagem numérica e sem demonstração de equivalência. As duas condições reproduzem essencialmente a mesma referência MILP quando completas, nos limites dos dados observados.

M2–M4 formais de N1/N2 não estão retidos: zero evaluation.json; numeric_reference_pass=NOT_AVAILABLE nas 64 fichas históricas. Não foram preenchidas por inferência, nem se reexecutou solve.py para obtê-las. Abertura do mapa não gera as saídas ausentes. A decisão de completar essas métricas fica para Henrique, em autorização posterior distinta.

Indicador público/interface disponível, que **não é M2 formal**:

| Nível | A | B | Só A / só B | p exploratório |
|---|---:|---:|---:|---:|
| N0 | 7/8 | 8/8 | 0 / 1 | 1,0000 |
| N1 | 16/16 | 16/16 | 0 / 0 | 1,0000 |
| N2 | 15/16 | 16/16 | 0 / 1 | 1,0000 |

## Limitações do avaliador e causas das reprovações

O histórico também reprova por forma textual/documental, não apenas por erro matemático demonstrado. C21 é sensível a déficit/deficit; C22 exige marcador FOPT; C02 depende de literais INJECT1/79.5. Carregar um domínio do JSON pode ser matematicamente correto e ainda falhar na busca literal. Estes rótulos não foram corrigidos após a abertura.

| Critério registrado | N1 A | N1 B | N2 A | N2 B |
|---|---:|---:|---:|---:|
| C02: literais de domínio | 0 | 3 | 0 | 1 |
| C21: marcador de déficit | 1 | 3 | 1 | 1 |
| C22: marcador FOPT | 3 | 1 | 3 | 2 |
| C20: verificação pública associada ao clipping | 0 | 0 | 1 | 0 |
| C26–C29: verificações adicionais N2 | — | — | 4 em cada item | 0 |

As contagens podem se sobrepor, não se somam como erros independentes. Os quatro casos N2 A adicionais falham em verificações de saída relacionadas aos regimes e restrições; ausência de campos não comprova isoladamente ausência da restrição no modelo. O diagnóstico matemático complementar também exige validação de mapeamento e não foi usado para reclassificar esses registros. A melhora aparente de B entre N1 e N2 não pode ser atribuída automaticamente à dificuldade: o instrumento e a extensão também influenciam o resultado.

O caso de coleta interrompida por limite de utilização, N2 / A / par09, permaneceu no denominador e conserva o PASS histórico atribuído à entrega preservada. O incidente operacional não foi transformado em FAIL matemático, nem a sessão foi repetida.

## Atendimento aos comentários do revisor

O parecer original e sua numeração ainda não estão disponíveis nesta consolidação. A matriz abaixo avalia as demandas relatadas por Henrique, sem apresentar paráfrases como citações do revisor.

| Demanda relatada | Evidência disponível | Situação / ação para o artigo |
|---|---|---|
| Aumentar amostra da comparação A×B | 16 pares por nível em N1/N2; 64 sessões novas; tabelas pareadas completas de M1 histórico | Atendido no desfecho histórico; falta decidir completude de M2–M4 |
| Investigar maior complexidade | N2 e contraste direto de diferenças +37,5 p.p.; p=0,238 | Análise concluída; resultado inconclusivo, sem alegação de robustez superior |
| Discutir efeito de teto | B100% em N0, nenhuma condição100% em M1 N1/N2; discordâncias1/10/8 | Atendido quanto à discussão; preservar limitação de poder/instrumento |
| Validade semântica e tipos de erro | Rótulos históricos completos, causas por critério e instrumentos adicionais preservados | Parcial: histórico não certifica correção global; 59 revisões rigorosas permanecem pendentes |
| Comparação numérica M2–M4 nos níveis novos | Não há registros privados suficientes | Pendente de decisão específica; não substituir por interface ou validação física |
| Benchmark físico uniforme e modelo versus OPM | Cinco pares físicos consolidados em diretório próprio | Atendido com ressalvas de domínio, solicitado/realizado e excessos FWIT |

O aumento da amostra e o benchmark físico foram efetivamente realizados; um resultado nulo ou inconclusivo é resposta válida à investigação, não motivo para repetir sessões ou mudar critérios. Não alegar atendimento literal integral sem conferir o parecer original.

## Encerramento e preservação

Concluída a comparação complementar pelo procedimento original, com N1/N2 M2–M4 formalmente indisponíveis. As 64 fichas principais continuam idênticas, com5 FAIL/59 PENDING. As 80 saídas matemáticas e a avaliação rigorosa permanecem próprias para aprofundamento, sem promoção ou substituição. Nenhum arquivo do manuscrito foi editado.

A sessão/analista que viu a associação A/B está exposto e não poderá atuar como revisor cego futuro dessas respostas. O pacote cego original e os hashes permanecem disponíveis para revisor/adjudicador independente em ambiente separado. Não fornecer a esse revisor este relatório, mapas, tabelas por condição ou resultados individuais.

Proveniência operacional: 497 hashes do pacote pré-abertura/fontes conferidos, compromissos dos mapas verificados e 8/16/16 pares completos. Uma inspeção autorizada dos cabeçalhos dos mapas antecedeu a revalidação dos manifestos no mesmo turno, invertendo a ordem operacional planejada; o desvio está registrado em AUTORIZACAO_CONCEDIDA_E_ACESSO.json. Os rótulos pré-fixados permaneceram idênticos e a verificação ocorreu antes dos cálculos/junção de resultados. O desvio não foi ocultado nem usado para alterar rótulos.
