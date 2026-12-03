# Avaliação matemática complementar V1 — critérios e limites

Esta é uma análise posterior, separada da campanha e do M1 original. Não altera critérios congelados, entradas, soluções experimentais, referências, protocolos ou artigo. Seu resultado global nunca é PASS: somente `FAIL` diagnóstico com contraexemplo de matriz capturada, ou `INSUFFICIENT`. Não interpretar ausência de contraexemplo como equivalência global.

## 1. Extração e isolamento

A rotina captura a primeira chamada real a scipy.optimize.milp. Apenas esse backend tem suporte; biblioteca ou interface diferente termina INSUFFICIENT. A extração não resolve o MILP nem altera o fonte. Identifica expressões afins q/r e, quando possível, regimes e interpolantes, por nomes/locais. O metadado diz explicitamente `mapping_independently_verified=false`: esse mecanismo é uma hipótese de mapeamento, não certificado de equivalência do programa. A primeira chamada pode ser um modelo auxiliar; finalidade e correspondência com a entrega exigem verificação independente antes de promoção à M1 principal.

Para N1/N2, os arquivos executados são originais encontrados pela coincidência dos hashes do ledger, nunca o código exibido com mascaramento. O mapa A/B não é aberto. N0 usa seu pacote original de quatro artefatos; o JSON correto é preparado em shared/.

Cada contêiner recebe somente os quatro artefatos obrigatórios disponíveis (solve.py, model.json, formulacao.md, evidence.json), JSON público, extract.py isolado de leitura e diretório temporário de exportação vazio. A pasta inteira do avaliador, matrizes de outros casos, fixtures e referências privadas não são montadas. Rede desabilitada, um CPU, 2 GiB, pids128, sem capabilities, no-new-privileges e /tmp efêmero. O nome aleatório permite encerrar o contêiner em timeout/interrupção. Exportação sem symlinks, no máximo32 MiB por arquivo; NPZ sem pickle, expansão total até64 MiB, até4096 variáveis/20000 linhas, dimensões e finitude verificadas. Violação de suporte/estrutura é INSUFFICIENT, não erro matemático automaticamente.

## 2. Domínio da avaliação

O grafo principal é capturado em P5, um dos cinco epsilons públicos. O nome de arquivo legado `wide.npz` NÃO significa epsilon=1e12. Os cinco epsilons públicos são capturados para a verificação de FWIT; a captura P5 é reutilizada. Nunca promover à M1 um contraexemplo obtido só com parâmetro fora dos cinco casos contratados.

Probes de completude são fixados independentemente das respostas: cantos, fronteiras/interiores de own_PWL e Q_PWL, interiores determinísticos (semente20261129) e, em N2, limiar90 e fronteira do grupo. Somente q admissíveis e com FWIT público abaixo do orçamento são utilizados. Até seis pontos igualmente espaçados por categoria, limite38. São24 em N0/N1 e31 em N2 nos dados vigentes. Essa cobertura não é exaustiva e não prova inclusão reversa. Pontos de igualdade exata e ±1e-4 próximos às fronteiras constam do gerador; subconjunto e tags ficam determinados pelo código congelado.

## 3. Testes por critério

- Domínios: maximizar/minimizar cada q no modelo capturado e comparar com o domínio público.
- Capacidade: maximizar soma q. Retirar uma linha redundante não é erro: os nós de Q2 podem impor implicitamente soma q≤636. O fixture dessa representação é correto. O mutante realmente incorreto remove a linha e estende o domínio PWL para permitir q acima da capacidade; a violação efetiva é detectada.
- FWIT: maximizar a função pública de r no modelo capturado, nos cinco orçamentos. O grafo P5 usa tolerância diagnóstica1e-5; as cinco verificações dedicadas usam excesso0,05. Ambos são diagnósticos mais estritos que o limite público1,0.
- Regimes N2: verificar as duas implicações no modelo, condicionando a variável de regime mapeada a0 ou1. Cardinalidade: buscar ponto com os três q estritamente acima de90. Grupo: maximizar soma q6:q8 e comparar com300. Ausência de mapeamento de regimes é INSUFFICIENT nesse item; o teste da projeção q não certifica binariedade.
- Clipping: juntar modelo candidato e implementação canônica pelo mesmo q e maximizar diferenças das vazões realizadas. Referência canônica também usa epsilon válido. Contraexemplo registra as duas soluções; os três regimes e igualdades são exercitados ainda por fixture independente de saturação.
- PWL: quando os interpolantes forem mapeados, comparar seus valores no grafo conjunto. Não exigir SOS2 por sintaxe; formulações adjacentes equivalentes são admitidas. Mapeamento ausente e liberdade auxiliar que não altera a otimização seguem inconclusivos.
- Completude/Big-M: fixar q e r em pontos da função pública e verificar admissão. Exclusão com status2 é evidência de restrição extra ou erro de representação, NÃO localização causal de Big-M. Pode decorrer de domínio, clipping, PWL ou outra restrição. Sem prova de mapeamento/certificação a exclusão requer revisão. Tempo esgotado não prova exclusão.
- Objetivo: diferenças de c'x em estados auxiliares não bastam para FAIL. Escala positiva e hipógrafo `max t, t≤FOPT` são fixtures corretos. A inferência de escala sem âncoras fica inconclusiva, sem fallback escala1. O teste decisivo procura ótimo comprovado do objetivo capturado que tenha FOPT público inferior a outro ponto público admitido pelo mesmo modelo. Exige status0 e coerência pública do ótimo e grava os dois pontos/certificados. Não confundir liberdade auxiliar com objetivo incorreto.

## 4. Solver e evidências

SciPy milp/HiGHS, uma thread, mip_rel_gap1e-9. Tempo uniforme0,5 segundo por MIP; diferenças de objetivo1 segundo e otimização do objetivo efetivo5 segundos. Captura limitada a45 segundos por epsilon, cinco capturas únicas. O orçamento não é ajustado por campanha, condição ou resultado observado. Recomenda-se ao orquestrador no máximo dois processos em paralelo.

Incumbente com violação pode constituir contraexemplo mesmo sem prova de otimalidade da busca, desde que sua admissibilidade esteja certificada. Guardas de resíduo máximo1e-6 para bounds, linhas e integralidade impedem usar incumbentes numericamente inviáveis. Soluções e vetores completos, q/r, metadados da matriz e resíduos são exportados; FWIT por política também referencia seu arquivo de matriz. Para objetivo incorreto, status0 do problema de otimização é obrigatório. Status1/timeouts sem contraexemplo válido são INSUFFICIENT.

## 5. Promoção à avaliação principal

Os limiares diagnósticos menores não substituem os originais: capacidade/domínios1e-5, r/R1e-3, FOPT/FWIT1,0. Qualquer promoção necessita: fonte original e hash; epsilon válido; verificação independente de que q/r/regimes são os observáveis corretos e a chamada capturada representa a formulação entregue; certificado primal; recomputação pública; incompatibilidade superior à tolerância principal; ausência de associação ao simples incidente de quota. Sem isso, o diagnóstico apenas auxilia revisão cega. `VERIFIED_ONE_WAY` de uma restrição não é PASS global nem prova de completude.

## 6. Validação antes da aplicação

As versões anteriores foram preservadas em backups/. O primeiro conjunto falhava em escala positiva e capacidade ausente; ambos foram corrigidos sem enfraquecer a prova exigida. O conjunto atual tem16 fixtures: referência, Big-M auxiliar, escala positiva, hipógrafo equivalente, capacidade implícita, violação efetiva de capacidade, domínio incorreto, igualdade de clipping ausente, adjacência ausente, Big-M insuficiente, objetivo invertido, FWIT ausente, N2 correto e três mutantes de cardinalidade/grupo/implicação. Há fixture independente dos regimes d<0,d=0,0<d<q,d=q,d>q e mutante sem saturação. ISOLATION_VALIDATION.json registra captura real em Docker de fixture confiável. Nenhum candidato experimental foi aplicado antes de FREEZE.json.

A enumeração sintética de clipping estendido não obriga um candidato a implementar ramos inalcançáveis: se os domínios públicos e limites válidos demonstram d<q em todo o conjunto, uma redução exata no domínio é admissível. O teste é de comportamento, não de contagem de regimes no código. A adequação numérica de um ramo sintético fora do domínio original não autoriza FAIL da M1 principal.
