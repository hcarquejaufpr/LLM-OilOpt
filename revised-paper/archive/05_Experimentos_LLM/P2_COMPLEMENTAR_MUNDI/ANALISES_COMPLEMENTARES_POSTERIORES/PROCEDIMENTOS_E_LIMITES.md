# Análises complementares posteriores — escopo e cegamento

Autorização: pedido de comparação por dois procedimentos e simulação de P3–P5 N2 em 29/11/2026. Nenhuma nova sessão experimental LLM. Nenhum protocolo/resultados originais substituído.

## Principal

As 64 fichas em pacote_cego permanecem intactas. O procedimento congelado classifica automaticamente contraexemplos e artefatos inválidos, sem PASS global por cinco pontos. Foram produzidos localizadores de evidência por critério em evidencias_principal/: são trechos com arquivo/linha, nunca provas por palavras-chave. Não foi encontrada duplicação exata de código+problema entre os 59 pendentes que permitisse compartilhar uma revisão integral sem exame adicional. Nenhum destes localizadores altera uma decisão principal.

## Original aplicado retrospectivamente a N1/N2

`avaliar_historico.py` importa o script original AV...P2_V3, preserva critérios C01–C25, conjunto ESSENTIAL, regras textuais, substituições por teste público P3 e decisão PASS na ausência de FAIL essencial. O teste público é o original de N0. O contrato/interface é executado nos cinco epsilons, com cópia dos mesmos quatro artefatos e o JSON público correto.

Somente N2 acrescenta C26 (binárias reportadas), C27 (implicações de regime), C28 (cardinalidade) e C29 (grupo), como itens essenciais verificados nos pontos reportados das cinco políticas. Isso adapta o teste comportamental para o problema novo, mas NÃO prova a presença de restrições inativas no código. Não acrescentamos novas inferências textuais ou alteramos os critérios antigos para fazer mais casos passarem. Falsos positivos/negativos das heurísticas originais permanecem possíveis.

Diferenças operacionais necessárias: execução candidata em Docker sem rede/referências e limites atuais de recursos/timeout, em lugar de subprocesso direto no host. Essa proteção não redefine a regra matemática de aprovação, mas pode afetar executabilidade. Registrar timeouts/falhas operacionais sem chamá-los automaticamente de erro matemático.

O script original também contém uma lista de prefixos numéricos conhecidos para detecção de hard-code; ela foi preservada, sem incorporar novos ótimos privados. Não foi aberto o mapa de condições. O coordenador localiza originais por hashes; o classificador não recebe condição como argumento.

## Rigoroso aplicado retrospectivamente a N0

`rigoroso_em_N0.py` utiliza assess() congelado e a suíte comportamental N1, com o JSON N0 e sem extensão N2. Cada caso recebe staging dos quatro artefatos e shared/problema_p2_public.json. Saídas em rigoroso_em_N0_validado/ são derivadas posteriores; as fichas antigas permanecem imutáveis.

Uma tentativa inicial omitiu o staging do JSON e gerou falhas de infraestrutura. Seus registros ficam em rigoroso_em_N0/ e INCID...STAGING_N0.json, mas estão explicitamente excluídos das comparações. Foram interrompidos os avaliadores antigos remanescentes e usada uma fila limitada de processos, preservando os resultados completos. Nenhuma sessão LLM foi repetida; somente avaliações derivadas foram corrigidas. Não usar a pasta inválida como resultado científico.

## Operação e paralelismo

Os resultados completos são preservados e pulados em retomadas do coordenador. A fila de avaliações complementares usa três processos, mais um processo para a revisão rigorosa N0 enquanto houver pendências. OPM tem execução separada de prioridade baixa e um núcleo. A aplicação original às formulações usa identificadores cegos; nenhum arquivo de tabela por A/B é liberado.

## Consolidação

COMPARACAO_CEGA_POR_CANDIDATO.csv e RESUMO_COMPARATIVO_CEGO.json registram N0/N1/N2 sem condições. Comparações são DEFINITIVE_AGREEMENT, DEFINITIVE_DISAGREEMENT ou UNRESOLVED. PASS antigo versus PENDING rigoroso é UNRESOLVED, não contradição demonstrada.

A tabela pedida por condições A/B fica bloqueada até o encerramento/freeze da M1 principal. Não unir os novos rótulos ao mapa antes desse gate. As 16 fichas rigorosas retrospectivas de N0 podem também exigir revisão cega antes de seus resultados finais. Não transformar PENDING em FAIL ou excluir esses casos silenciosamente dos denominadores.

A falha de coleta por limite de uso é mantida como incidente operacional externo, em registro separado. Não recebe FAIL matemático por causa do código de saída da coleta. A formulação parcial preservada é examinada pelas mesmas regras de artefatos/funções; qualquer classificação matemática exige evidência independente do incidente.

## Validação física

opm_n2.py foi iniciado por autorização expressa atual. P1/P2 são reaproveitados; somente P3/P4/P5 novos são executados. Resultados ficam em validacao_fisica_n2/, sem acesso pelo avaliador cego. Não executar física por resposta LLM e não usar discrepâncias OPM/surrogate para mudar M1 ou declarar ganho físico.
