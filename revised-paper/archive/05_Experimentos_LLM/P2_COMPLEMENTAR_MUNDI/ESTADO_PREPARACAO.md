# Estado da preparação — gate BLOQUEADO

Nenhuma das 64 sessões oficiais foi iniciada. N0 e o artigo foram preservados.

## Concluído nesta rodada

- N1 e N2 materializados em diretórios próprios, com JSON, prompts e suíte pública de contrato. A auditoria está em auditoria_testes.md.
- N1: comparação estrutural reversível comprova preservação dos dados, conjunto factível e definições; removidos clip_requirement e optimization.pwl_method. Resultado em equivalencia_n1.json. A interpolação exata continua definida em linguagem comportamental. Os limites auxiliares foram mantidos.
- N2: enumeração dos sete regimes operacionais admissíveis confirmou as cinco referências do protótipo, diferença máxima FOPT 0,0000011. Resultado em validacao_n2_enumeracao.json. Controle independente apenas da nova disjunção; núcleo clipping/PWL compartilhado, sem afirmar validação inteiramente independente.
- Avaliadores privados derivados rejeitam regimes inválidos, clipping errado e FOPT incorreto. Oito testes executados, registrados em testes_avaliadores.json. Esses testes usam respostas conhecidas exclusivamente como fixtures privadas, nunca como sessões oficiais.
- Matriz fixa de 64 sessões: 16 pares por nível, oito AB e oito BA, níveis intercalados por pares. Semente 20261128.
- Controlador campanha.py: trava de processo, checkpoint anterior à chamada, preservação de falhas, timeout, parada em incidente, comandos de progresso e retomada; recusa repetir sessões iniciadas. Apenas sintaxe e bloqueio de início testados.
- Scripts para pacote cego, congelamento M1, avaliação numérica isolada por Docker e consolidação estatística implementados, ainda sem validação integral.
- Autenticação havia respondido a chamada neutra na rodada anterior. Nesta rodada apenas legibilidade da credencial e imagem verificadas. Espaço livre medido: aproximadamente 4,7 GB. Quota restante não verificada.

## Bloqueios objetivos

Consultar gate.json. Ele permanece ready=false: não existe manifesto científico congelado e validado.

O pacote cego atualmente copia os quatro artefatos brutos. evidence.json e textos podem revelar B. Ainda é necessária uma transformação auditável para remover indícios sem ocultar erros de formulação e uma adjudicação semântica validada. O script original faz inferências textuais específicas de N0; aplicá-lo automaticamente a N1/N2 não preservaria M1. A implementação atual exige fichas PASS/FAIL após revisão e não produz automaticamente M1 científico. Não chamar isso de avaliação cega plenamente preparada.

Não foram completados testes integrados de interrupção/retomada, segregação e consolidação. A implementação secundária M4 contém monotonicidade descritiva e ainda precisa ser alinhada ao procedimento original. Não habilitar o gate manualmente para contornar esses bloqueios.

## Comandos

A partir deste diretório:

```bash
python3 preflight_recursos.py
python3 campanha.py progress
tail -f campanha.log
```

Comandos implementados para uso APÓS resolução dos bloqueios e congelamento. Atualmente run/resume recusam iniciar:

```bash
nohup python3 -u campanha.py run > terminal.log 2>&1 < /dev/null &
nohup python3 -u campanha.py resume > terminal_retomada.log 2>&1 < /dev/null &
```

Após encerrar todas as sessões e preparar/adjudicar o pacote cego:

```bash
python3 campanha.py blind
python3 campanha.py freeze-m1
python3 avaliar_numericamente.py
python3 campanha.py consolidate
```

A consolidação contém McNemar bilateral por nível e teste exploratório por permutação das diferenças pareadas B−A entre níveis, com semente 20261128 e 99999 permutações. A permutação pressupõe intercambiabilidade entre níveis; não é apresentada como identificação causal nem equivalência. Todo o plano e sua implementação precisam passar pelo gate antes das sessões oficiais. Não usar resultados_parciais.json como relatório final.

## Atualização após revisão independente

O registro acima descreve a preparação anterior. As correções e evidências novas constam em `REVISAO_METODOLOGICA_20261128/ATUALIZACAO_01/ajustes_revisao/RELATORIO_AJUSTES.md`. Testes públicos comportamentais restaurados, separação da avaliação privada corrigida, M3/M4 alinhados, rubrica M1 com evidências e validação, incidentes e retomada testados com fixtures. Não houve execução oficial. Aprovação e congelamento operacional continuam pendentes.

## Congelamento após aprovação

Operação liberada pelo gate e entradas congeladas, sem execução oficial. Ver `COMANDOS_TERMINAL.md` e `congelamento/RELATORIO_CONGELAMENTO.md`. M1 automático é triagem parcial comprovável: casos sem prova global permanecem para revisão humana cega, podendo chegar a 64. Não há promessa de consolidação final sem essa revisão. Plano OPM separado, nenhuma simulação executada. Snapshot de revisão: `ATUALIZACAO_02_CONGELAMENTO`.
