# Triagem M1 — relatório cego

64 formulações triadas segundo o protocolo congelado. Classificação automática definitiva: 5 FAIL por contraexemplos públicos; 0 PASS semântico global. Permanecem 59 PENDING, exigindo revisão complementar cega. Coleta operacional: 63 sessões finalizadas e uma falha preservada, sem repetição.

Congelamento, compromisso do mapa e hashes das representações mascaradas verificados. Os cinco FAIL passaram na validação das fichas automáticas. Não foram reveladas associações A/B nem usadas soluções privadas na triagem. M1 permanece aberta: nenhum congelamento final, comparação por condição ou avaliação privada M2–M4 foi iniciado nesta etapa.

Os casos PENDING devem ser revisados por critério, com arquivo/trecho/equação e justificativa; conferir mascaramento antes de fornecer as fichas ao revisor. O revisor não deve ter acesso ao mapa, condições ou referências privadas. Inspecionar especialmente domínio inteiro, clipping, suficiência de Big-M, adjacência, restrições adicionais e regimes/cardinalidade/grupo quando aplicáveis. Resolver dúvidas por adjudicação cega, preservando o histórico; não repetir sessões para esclarecer a formulação. Acertar os cinco pontos não prova validade global.

Após completar as fichas: executar terminal.py consolidate, que exige M1 completa, congela os resultados e somente então libera avaliação privada e consolidação M1–M4. Aplicar McNemar bilateral por nível e o contraste exploratório congelado das diferenças pareadas entre níveis. N0×N1 continua comparação histórica. Não alterar critérios após resultados.

OPM é independente: pode ocorrer em paralelo com revisão M1, usando somente P3/P4/P5 das referências N2; P1/P2 históricos são reaproveitados. Não simular por resposta LLM. Recursos observados: aproximadamente 3,9 GiB de disco e 3,0 GiB de RAM disponíveis; os três casos históricos equivalentes em tamanho ocuparam cerca de 540 MiB no total, sem garantia de igual consumo nas novas simulações. Conferir recursos ao iniciar e manter resultados físicos fora da avaliação cega. Nenhuma simulação foi iniciada nesta etapa.
