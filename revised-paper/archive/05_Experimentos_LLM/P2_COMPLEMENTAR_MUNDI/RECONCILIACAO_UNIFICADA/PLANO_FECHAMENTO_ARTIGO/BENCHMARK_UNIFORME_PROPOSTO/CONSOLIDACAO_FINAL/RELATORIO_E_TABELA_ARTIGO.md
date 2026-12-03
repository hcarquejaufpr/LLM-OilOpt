# Comparação física N0/N1: otimização e distribuição de mínima dispersão

Consolidação de simulações existentes. Nenhum Flow, solver, sessão LLM ou mapa A/B foi executado/aberto nesta análise. O manuscrito e os protocolos congelados foram preservados.

As quatro novas simulações terminaram em sequência em 29/11/2026, entre 14h33 e 14h38; tempo somado de execução dos casos: 325,65 s (5 min 26 s). P5 foi reaproveitada.

## Tabela para o artigo

Comparação em horizonte de 3.600 dias. U = distribuição de mínima dispersão sob os domínios originais; O = otimizada. Q realizado é FWIT/3.600, evitando confundi-lo com a vazão solicitada. Volumes em Sm³, vazões em Sm³/d e pressão em bar absoluto.

| Política | Alocação | Q solicitado | Q realizado | FOPT | FWIT | WBHP máxima |
|---|---|---:|---:|---:|---:|---:|
| P1 | U | 421,592 | 421,591 | 489.746,19 | 1.517.727,50 | 416,476 |
| P1 | O | 421,592 | 421,591 | 489.812,72 | 1.517.727,50 | 416,491 |
| P2 | U | 485,484 | 485,483 | 491.731,06 | 1.747.737,12 | 417,896 |
| P2 | O | 485,484 | 484,467 | 497.618,41 | 1.744.080,50 | 420,000 |
| P3 | U | 549,628 | 549,604 | 496.894,47 | 1.978.575,50 | 420,000 |
| P3 | O | 549,628 | 540,630 | 503.114,44 | 1.946.268,50 | 420,000 |
| P4 | U | 617,587 | 614,540 | 501.803,78 | 2.212.344,25 | 420,000 |
| P4 | O | 617,587 | 596,259 | 509.042,47 | 2.146.531,25 | 420,000 |
| P5 | U | 636,000 | 631,266 | 502.965,62 | 2.272.558,00 | 420,000 |
| P5 | O | 636,000 | 613,707 | 509.861,91 | 2.209.346,25 | 420,000 |

Todos os pares têm o mesmo total solicitado (diferença máxima de arredondamento 2,3×10⁻¹³ Sm³/d). P1/P2 não são oito vazões iguais: os limites mínimos de alguns poços impedem essa igualdade. INJECT1 permanece em 79,5. A justificativa da família e a definição convexa do comparador estão em ../DEFINICAO_COMPARADOR.md.

## Ganhos observados

Diferenças calculadas com valores não arredondados. Ganho de óleo = FOPT(O)−FOPT(U); percentual sobre FOPT(U). Economia de água = FWIT(U)−FWIT(O); percentual sobre FWIT(U).

| Política | Ganho de óleo (Sm³) | Ganho de óleo (%) | Economia de água (Sm³) | Economia de água (%) |
|---|---:|---:|---:|---:|
| P1 | 66,53 | 0,0136 | 0,00 | 0,0000 |
| P2 | 5.887,34 | 1,1973 | 3.656,62 | 0,2092 |
| P3 | 6.219,97 | 1,2518 | 32.307,00 | 1,6328 |
| P4 | 7.238,69 | 1,4425 | 65.813,00 | 2,9748 |
| P5 | 6.896,28 | 1,3711 | 63.211,75 | 2,7815 |

Não somar os ganhos entre políticas como produção adicional de uma campanha: são alternativas para o mesmo reservatório e horizonte. Não estimar significância a partir das cinco políticas determinísticas como se fossem replicações independentes.

## Interpretação do efeito da água e da distribuição

Em P1, o FWIT e a média realizada são iguais nas duas alocações, enquanto a distribuição por poço é diferente: o ganho observado de 66,53 Sm³ (0,0136%) é compatível com um efeito da alocação nesse caso, sem consumo adicional de água. A magnitude é pequena e não houve estudo de sensibilidade ao erro numérico/tolerâncias do simulador; não afirmar ganho fisicamente robusto ou estatisticamente significativo.

Em P2–P5, a otimização produz mais óleo com menos água efetivamente injetada. Assim, o aumento de produção não pode ser explicado por maior quantidade total de água nessas comparações. A evidência suporta vantagem conjunta observada de produção e consumo de água em relação ao comparador sob a mesma solicitação total. A resposta a controles de pressão e a distribuição temporal/espacial da injeção também fazem parte do resultado operacional.

Não foi isolado um efeito causal puro da distribuição sob FWIT exatamente igual em P2–P5: o realizado difere entre alocações. Não inventar uma decomposição percentual entre “distribuição” e “quantidade”, nem corrigir linearmente FOPT/FWIT para estimar um contrafactual. O cenário não demonstra ótimo físico global e não mede vantagem de A sobre B.

O arquivo VAZOES_POR_INJETOR.csv contém as solicitações e médias WWIR realizadas de todos os 80 pares poço/cenário. A soma das médias WWIR é uma aproximação a partir de passos de relatório e difere ligeiramente de FWIT/T; usar FWIT/T na tabela de orçamento acumulado, preservando ambas as leituras no CSV completo. Em P5, por exemplo, as médias WWIR totalizam 631,296 (U) e 613,921 (O), versus 631,266 e 613,707 pelo acumulado.

## Validade computacional e limites operacionais

Conferidos 118 hashes de fontes, liberação, staging e outputs; todos correspondem aos manifestos. Os dados finais dos dez casos foram relidos diretamente dos SMSPEC/UNSMRY: FOPT/FWIT coincidem com os JSON/inventário, os dez horizontes têm 3.600 dias e 120 passos de relatório, os acumulados são não decrescentes e os schedules reproduzem as vazões de referência/aprovadas. Os quatro checkpoints novos estão finished, com stderr vazio e registro de um processo MPI/uma thread; P5 permanece reused.

A pressão máxima registrada nos 120 passos de relatório é ≤420 bar em todos os dez casos; os novos setpoints respeitam os domínios originais. O teste estrito de domínio com margem 10⁻⁹ detectou um excesso de 8,16×10⁻⁹ Sm³/d em INJECT8 da referência otimizada histórica P5 (112,50000000816117 contra 112,5). É arredondamento do vetor histórico na escala abaixo da tolerância 10⁻⁸ usada para conferir o schedule pelo procedimento físico original; o alerta foi preservado, sem alterar o vetor, o rótulo científico ou os critérios. Dos 276 testes documentados, 275 passaram e este alerta histórico foi explicado.

Os logs contêm avisos de keywords do deck/saída, incluindo NOECHO, itens de WELLDIMS, EXCEL e WELSPECS em restart. Não foram tratados como inexistentes; as quatro execuções atingiram a conclusão com o horizonte completo. O wrapper registrado chama /usr/bin/flow, cujo hash foi conferido; os novos logs identificam Flow 2026.04. O reuso P5 mantém a limitação histórica de recibo de versão menos detalhado.

### Orçamento FWIT (epsilon)

Conclusão computacional e atendimento à pressão não significam atendimento físico ao orçamento de água do MILP.

| Política | Excesso FWIT otimizada (Sm³) | Excesso FWIT uniforme (Sm³) |
|---|---:|---:|
| P1 | 5.618,09 | 5.618,09 |
| P2 | 16.028,89 | 19.685,51 |
| P3 | 2.274,69 | 34.581,69 |
| P4 | -13.404,76 | 52.408,24 |
| P5 | -80.155,08 | -16.943,33 |

Sinal positivo indica excesso; negativo indica folga. Otimizadas excedem epsilon em P1–P3; uniformes em P1–P4. O comparador foi definido por mesma vazão solicitada e domínios; não foi ajustado para obter viabilidade no mesmo orçamento FWIT. Relatar essa limitação junto à comparação. WBHP continua validação externa, sem introdução no MILP.

## Atendimento ao comentário do revisor

Quanto ao pedido relatado por Henrique de comparar a distribuição otimizada com distribuição uniforme nas mesmas vazões totais, o benchmark está concluído: cinco totais solicitados pareados, quatro simulações novas e uma reutilizada; óleo, água e pressão consolidados. Atendimento ao pedido relatado: **atendido com ressalvas explícitas de domínio e água realizada**.

A expressão “uniforme” deve ser qualificada como “mais uniforme possível dentro dos domínios”, especialmente em P1/P2. Não afirmar comparação sob a mesma água realizada em P2–P5. Se o comentário exigir literalmente oito vazões iguais ou mesmo FWIT, isso não é atendido pelo desenho aprovado; a primeira exigência é incompatível com INJECT1 fixo fora de P5, e a segunda não foi controlada. O parecer original e sua numeração não foram fornecidos/localizados nesta consolidação, portanto não se certifica atendimento literal integral.

Sugestão de resposta, a ser conferida contra o texto original do parecer: “Incluímos um benchmark físico no OPM Flow com a distribuição de menor dispersão admissível nos domínios dos injetores, mantendo os totais solicitados das cinco políticas de referência. A produção otimizada foi maior entre 0,014% e 1,443%; a água efetivamente injetada foi igual em P1 e menor entre 0,209% e 2,975% em P2–P5. Os ganhos observados não decorreram de maior injeção acumulada. Explicitamos que o pareamento é pela vazão solicitada, que a igualdade entre todos os poços é limitada pelos domínios e que os resultados não demonstram ótimo físico global.”

Os arquivos deste diretório são consolidações independentes para revisão; nenhuma alteração foi incorporada ao artigo. O cegamento das campanhas LLM permanece preservado.
