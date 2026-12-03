# Proposta de abertura controlada — comparação histórica complementar N0/N1/N2

Estado: AGUARDA APROVAÇÃO EXPLÍCITA DE HENRIQUE. Nenhum mapa foi aberto nesta preparação. Esta proposta não é autorização de abertura, encerramento da M1 principal ou alteração de protocolo.

## 1. Pergunta e desfecho que serão efetivamente analisados

Comparar A e B pelo procedimento decisório original, usando exclusivamente rótulos e evidências já produzidos: N0 original; N1/N2 pela aplicação retrospectiva do mesmo avaliador, com apenas C26–C29 acrescentados para as restrições públicas de N2. Denominação obrigatória: **análise complementar posterior pelo procedimento original**. Não a apresentar como resultado confirmatório nem substituir a avaliação rigorosa principal congelada.

M1 histórico é conformidade ao procedimento original de avaliação, cuja implementação mistura verificações públicas e heurísticas documentais. Não constitui certificação global de equivalência matemática. Preservar PASS/FAIL exatamente como registrados, incluindo os casos afetados por marcadores textuais; não reclassificar depois de conhecer A/B.

Não executar candidato, solver, avaliador, Docker, LLM ou OPM. Não executar os comandos antigos de consolidate/ANALISAR: eles podem exigir fechamento principal ou executar candidatos. A futura junção autorizada será somente leitura e agregação de resultados retidos, em saída separada.

## 2. Estado agregado antes de abrir as condições

| Nível | Sessões / pares | M1 histórico PASS / FAIL | Taxa agregada | Indicador teste público/interface PASS | Comparação privada nas fichas históricas |
|---|---:|---:|---:|---:|---|
| N0 | 16 / 8 | 15 / 1 | 93,75% | 15/16 | NOT_AVAILABLE |
| N1 | 32 / 16 | 22 / 10 | 68,75% | 32/32 | NOT_AVAILABLE |
| N2 | 32 / 16 | 20 / 12 | 62,50% | 31/32 | NOT_AVAILABLE |

O indicador público/interface **não substitui a M2 formal**: a execução histórica combina teste público e presença da interface/saída nas cinco políticas; a M2 privada original valida também invariantes e resultados das cinco políticas. Os mesmos nomes não tornam os procedimentos idênticos.

N0 tem relatório M1–M4 congelado já existente, a reutilizar sem reexecução após aprovação. N1/N2 têm zero arquivos runs/*/evaluation.json. Todas as 64 fichas históricas registram numeric_reference_pass=NOT_AVAILABLE. Na aplicação histórica, candidate_output utilizou diretórios temporários descartados; os JSON finais retidos não contêm os cinco vetores/valores necessários para recompor M3/M4 completos.

**Limite de entrega sob a proibição de novas avaliações:** é possível concluir A×B de M1 histórico e do indicador público/interface; M2 formal, M3 e M4 de N1/N2 permanecerão NÃO DISPONÍVEIS se não houver resultados numéricos retidos suficientes. Não preencher ausência com FAIL, zero erro ou PASS. A abertura do mapa não resolve essa falta. N0 M1–M4 será apresentado com sua cobertura histórica efetiva. Qualquer futura produção das avaliações ausentes exigiria autorização distinta, que não integra esta proposta.

## 3. Preservação prévia e separação dos procedimentos

Antes da abertura, comprometer por SHA-256:

- os 80 rótulos históricos completos e sua procedência (RESULTADOS_PRE_ABERTURA_CEGOS.json/csv);
- as 64 fichas da M1 principal: 5 FAIL e 59 PENDING, sem modificação ou encerramento artificial;
- pacotes cegos, rubricagem/protocolo, código decisório original e extensão N2 já aplicada;
- resultados/validações/congelamento do avaliador matemático e resultados rigorosos, inclusive 15 pendências retrospectivas N0;
- o presente plano, disponibilidade das métricas e compromisso existente do mapa.

MANIFESTO_FONTES_PRE_ABERTURA.json registra os arquivos; PRESERVACAO_M1_PRINCIPAL.json registra os hashes das fichas. O snapshot é anterior à consulta A/B; não prova retroativamente ausência de qualquer exposição histórica. Não sobrescrever snapshots anteriores nem protocolos. Fichas pendentes não viram PASS por ausência de contraexemplo ou FAIL por simples diagnóstico da matriz.

Criar depois da aprovação apenas um congelamento do endpoint histórico pós-hoc, separado de congelamento_m1.json. O gate principal continua intacto. A autorização desta via não permite contornar o gate preenchendo fichas ou atribuir conclusão principal à análise histórica.

## 4. Responsabilidades e manutenção da revisão cega futura

Henrique é a autoridade metodológica e custodiante da autorização. O Orchestrator fará a junção/análise pós-hoc somente após essa autorização. A partir do acesso à associação, esse analista e sua sessão/contexto deixam de ser elegíveis como revisores cegos das mesmas respostas.

Revisor e adjudicador futuros devem ser independentes de quem viu o mapa, sem exposição à associação ou aos resultados por candidato/condição. Recebem somente uma cópia do pacote cego e especificação pública; não recebem referências privadas, logs de coleta, diretórios runs, resultados históricos por candidato, mapas, tabelas de discordâncias identificadas ou saídas desta análise. Registrar identidade, declaração de exposição e inspeção do mascaramento segundo o protocolo existente. O nível N1/N2 pode ser conhecido; a condição A/B permanece oculta ao revisor.

Não prometer cegamento perfeito: estilo e estrutura podem sugerir tratamento. A pasta de trabalho está com permissão 700, mas o mesmo usuário Ubuntu continua podendo acessar ambas as áreas; essa permissão não isola papéis que compartilham a mesma conta. Preferir entrega do pacote cego em outra conta/ambiente ou a um revisor externo, mantendo a área de análise sob custódia separada. Se alguém já viu A/B, designar outro revisor; não alegar que a exposição foi revertida.

A possibilidade de revisão cega é preservada pelo pacote e por essa separação de pessoas/contextos; não exige que o analista permaneça cego depois da autorização. As 59 pendências podem ser resolvidas futuramente sem substituir rótulos históricos. Avaliadores rigoroso e matemático ficam como resultados próprios para dissertação, com seus limites de validação e sem promoção automática à M1 principal.

## 5. Abertura operacional após aprovação

1. Registrar autorização explícita de Henrique, data, escopo e hash do presente plano. Até lá AUTORIZACAO_ABERTURA.json mantém authorized=false.
2. Revalidar os hashes dos rótulos e critérios. Divergência interrompe a junção e exige incidente; não recalcular rótulos para fazê-los coincidir.
3. Somente então consultar os mapas existentes, verificar compromisso/integridade e unicidade de chaves e juntar IDs cegos a nível, par e condição. Cobertura esperada: N0 8 pares, N1 16, N2 16, cada par com exatamente A e B. Não inventar ou reconstruir pareamentos pela ordem dos arquivos. Inconsistência interrompe a análise afetada.
4. Registrar momento e responsável pelo primeiro acesso. Preservar tabela individual de associação em área restrita. Relatório para o artigo usa agregados por nível/condição; não distribui a associação a revisores cegos futuros.
5. Produzir relatórios exclusivamente pós-hoc em nova saída: taxas, tabelas pareadas, estatística, faltantes e limitações; preservar os relatórios históricos/rigorosos/matemáticos separados.

Não está autorizada nesta preparação a etapa 3. N0 já teve abertura na campanha original; reutilizar sua associação congelada após aprovação não será descrito como novo cegamento histórico.

## 6. Regras estatísticas fixadas antes da abertura

Unidade independente: bloco pareado de sessões. As cinco políticas são medidas internas da sessão e não aumentam n. Não selecionar sessões, pares ou critérios com base no resultado. Manter todas as entregas históricas registradas, incluindo a parcial, sem repetir coleta.

Para cada nível e desfecho binário disponível, reportar numerador/denominador por condição e tabela 2×2 pareada: ambos PASS, apenas A PASS, apenas B PASS, ambos FAIL. Para M1 histórico, os denominadores são 8 sessões por condição em N0 e 16 em N1/N2. A diferença de taxas B−A é (apenas B−apenas A)/n.

M1 e M2 formal, onde disponível: teste exato bilateral de McNemar, mantendo o procedimento original. Se b=apenas B PASS, c=apenas A PASS, o teste é binomial com n=b+c e probabilidade 1/2; p bilateral, limitado a1. Sem discordâncias, p=1. Não usar qui-quadrado assintótico com poucas discordâncias. O indicador público/interface pode ter sua própria tabela/teste exploratório, explicitamente separado de M2 formal. Ausência de M2 formal não pode gerar p dessa métrica.

Manter p brutos e caráter exploratório do procedimento original; não usar p<0,05 isolado para declarar superioridade ou selecionar quais níveis relatar. Explicitar múltiplos desfechos/contrastes. Ausência de significância não significa equivalência. Não introduzir margens de equivalência retrospectivamente.

M3, somente onde houver cinco saídas numéricas retidas e comparáveis: erros absolutos FOPT/FWIT por política, MAE/RMSE/máximo por sessão, máximo dos erros q/r; agregados e diferenças B−A somente em pares numericamente completos. Reutilizar testes exatos de sinais do procedimento original, com empates e faltantes explicitados. Não transformar métricas contínuas em McNemar sem uma classificação binária congelada. Não supor unicidade dos vetores ótimos. Neste inventário, N1/N2 não dispõem desses registros.

M4, somente com cinco políticas válidas: preservar a regra original de ranking FOPT[i] < FOPT[i+1]+1e-9 e trade-off P4→P5 com FOPT5>=FOPT4−1e-9 e FWIT5>=FWIT4−1e-9. Relatar os dois componentes e cobertura; não substituir por monotonicidade de FWIT em todas as políticas ou tolerância1. Ausência das saídas implica não avaliado, não reprovação. Preservar sentinelas históricas de N0 com nota operacional.

Falha por limite de utilização: manter incidente operacional separado do juízo matemático. Conservar o rótulo histórico realmente atribuído à entrega preservada; não criar FAIL semântico pelo exit code, não excluir silenciosamente sessão/par, nem recodificar uma ficha. Se um resultado formal não existe, registrar indisponível. Mostrar denominadores planejados e efetivamente avaliados; qualquer análise de casos completos identifica os pares omitidos e risco de seleção. Não fazer exclusão de sensibilidade seletiva após a abertura.

## 7. Complexidade e efeito de teto

Contraste direto já previsto: para cada par i, d_i=I(B_PASS)−I(A_PASS). Comparar Δ=mean(d_N2)−mean(d_N1), em pontos percentuais. Reutilizar a permutação exploratória independente das diferenças entre níveis, 99999 reamostragens, semente20261128, bilateral, conforme código existente; registrar versão SciPy e convenção de cálculo. Essa permutação pressupõe intercambiabilidade das diferenças sob a hipótese nula; é uma suposição, não garantida pelo intercalamento. Não apresentar seu p como teste causal exato garantido pela randomização de complexidade. Se o pareamento válido ou essa hipótese não puderem ser sustentados, reportar Δ descritivo e limitar a inferência; não trocar por outro teste após ver os resultados.

Esse contraste avalia se a diferença observada entre condições se modifica; não comparar “significativo em N2” com “não significativo em N1” como prova de interação. Uma possível mudança será específica à extensão N2 aprovada e ao avaliador usado. N0×N1 é histórico/exploratório, com diferenças temporais, prompts/testes e possível versão do modelo. Aumento de n melhora resolução/precisão potencial, não é intervenção que por si cause mudança na qualidade da LLM.

Efeito de teto: reportar falhas, saturação por condição e número de discordâncias, antes de interpretar p. A resolução de uma sessão é 12,5 pontos percentuais em N0 e 6,25 em N1/N2. Taxa100% não demonstra perfeição, equivalência nem superioridade; poucos pares discordantes limitam a informação comparativa. As taxas agregadas atuais 93,75%,68,75%,62,50% não revelam se uma condição permanece no teto, nem isolam dificuldade de artefatos lexicais do avaliador.

## 8. Limitações a acompanhar a tabela do artigo

- Pós-hoc: a análise histórica foi escolhida após conhecer resultados agregados e limitações dos avaliadores, ainda antes da abertura nova A/B. Não é pré-registro anterior à coleta.
- O original é reprodutível como procedimento decisório, mas pode reprovar por vocabulário/literais (C21 acentuação de déficit, C22 marcador FOPT, C02 INJECT1/79.5), e testes pontuais não provam o conjunto factível global. Sem corrigir esses rótulos nesta análise.
- N2 requer extensão C26–C29; o instrumento não é literalmente idêntico em todos os itens, embora mantenha a regra decisória e requisitos adicionais públicos. Distinguir dificuldade da tarefa de sensibilidade à documentação/saída.
- Diagnósticos matemáticos de matriz não são erros globais confirmados sem validação independente de mapeamento; ausência de contraexemplo não é PASS. Não usar esses diagnósticos para alterar os rótulos desta comparação.
- M3/M4 de N1/N2 e M2 formal não são recuperados pela abertura se não estiverem retidos; informar indisponibilidade, sem simular completude. A validação física das referências não substitui avaliação das respostas da LLM.

## 9. Texto de aprovação sugerido

“Autorizo a abertura controlada exclusivamente para a análise complementar posterior pelo procedimento original, conforme PROCEDIMENTO_E_PLANO.md. Mantenho intactos os protocolos, as 59 pendências principais e os resultados rigorosos/matemáticos; a revisão cega futura será feita por pessoa/contexto sem exposição ao mapa. A autorização permite somente junção e consolidação de resultados existentes, sem novas avaliações, campanhas ou simulações. Métricas sem dados serão identificadas como indisponíveis.”
