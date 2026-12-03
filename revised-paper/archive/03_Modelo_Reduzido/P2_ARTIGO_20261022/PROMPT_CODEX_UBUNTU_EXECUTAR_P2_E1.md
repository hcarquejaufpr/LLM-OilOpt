# Prompt para Codex no Ubuntu — preparar e executar P2-E1

Você está trabalhando no repositório local:

`~/Pesquisa_Mestrado`

Antes de qualquer alteração:

1. execute `git pull origin main`;
2. leia integralmente:
   - `AGENTS.md`
   - `01_Obsidian/Research/BENCHMARK_P2_ARTIGO.md`
   - `01_Obsidian/Research/DESENHO_FISICO_P2_ARTIGO.md`
   - `03_Modelo_Reduzido/P2_ARTIGO_20261022/MATRIZ_P2_E1_E2.csv`
   - `03_Modelo_Reduzido/P2_ARTIGO_20261022/PROTOCOLO_PRE_OPM_P2.md`
   - `03_Modelo_Reduzido/P2_ARTIGO_20261022/PLANO_SELECAO_SURROGATES_P2.md`

## Objetivo desta execução

Preparar e executar **somente os 12 casos P2-E1** de identificação física de INJECT2, INJECT4 e INJECT5.

NÃO executar os oito casos `P2R01`–`P2R08` da fase P2-E2.

Os casos E2 são teste reservado e devem permanecer sem resultados até que:
- os 12 E1 tenham terminado;
- FOPT e FWIT sejam calibrados;
- família e coeficientes dos surrogates sejam congelados.

## Matriz autorizada

Use somente as linhas com:

`role = E1_CALIBRACAO_OFAT`

em:

`03_Modelo_Reduzido/P2_ARTIGO_20261022/MATRIZ_P2_E1_E2.csv`

São 12 casos:
- INJECT2 = 69,5 / 59,5 / 49,5 / 34,5;
- INJECT4 = 69,5 / 59,5 / 49,5 / 34,5;
- INJECT5 = 69,5 / 59,5 / 49,5 / 34,5;

com os demais injetores em 79,5 Sm³/d e INJECT1 = 79,5 Sm³/d.

Não criar casos adicionais e não alterar setpoints.

## Infraestrutura P2-E1 já preparada

NÃO criar novos runners, staging scripts ou consolidadores.

Use exclusivamente:

- `stage_p2_e1.py`
- `run_p2_e1.py`
- `consolidar_p2_e1.py`

Todos estão em:

`03_Modelo_Reduzido/P2_ARTIGO_20261022/`

Eles foram derivados da infraestrutura homologada da Etapa 2 e já contêm:
- staging do deck;
- alteração de `SCHEDULE_NEW.INC`;
- hashes;
- recibos;
- execução sequencial;
- proteção contra rerun;
- extração por `opm.io.ecl.ESmry`;
- consolidação sem ajuste de surrogate.

O Codex deve primeiro revisar esses três scripts por consistência com a matriz e com `AGENTS.md`, mas não deve substituí-los por uma nova implementação sem encontrar um defeito concreto.

## Diretório de trabalho

Criar, se ainda não existir:

`03_Modelo_Reduzido/P2_ARTIGO_20261022/cases/`

Cada caso deve ficar em:

`cases/<case_id>/`

Não modificar nem apagar os resultados das campanhas anteriores.

## Perfil de execução OPM

Manter o perfil conservador já homologado:

- um `flow` por vez;
- um processo MPI;
- `OMP_NUM_THREADS=1`;
- `OPENBLAS_NUM_THREADS=1`;
- `MKL_NUM_THREADS=1`;
- `OMP_THREAD_LIMIT=1`;
- `OMP_DYNAMIC=FALSE`;
- uma CPU lógica via `taskset`;
- `nice -n 15`;
- horizonte = 3600 dias.

Se a CPU lógica 3 não estiver disponível, pare e reporte; não escolha outra silenciosamente.

Não executar em paralelo.

## Preflight obrigatório

Antes do primeiro caso:

1. confirme que não existe outro processo `flow` ativo;
2. confirme presença do executável `flow`;
3. confirme `/usr/bin/prterun`;
4. confirme CPU lógica 3 disponível;
5. confirme RAM disponível >= 1,5 GiB;
6. confirme swap usada <= 3,8 GiB;
7. confirme que os arquivos fonte do deck existem;
8. confirme que a matriz local é idêntica à versionada no Git;
9. gere hashes SHA-256 dos inputs staged.

Se qualquer preflight falhar, NÃO rode OPM.

## Runner

Use o runner já versionado:

`03_Modelo_Reduzido/P2_ARTIGO_20261022/run_p2_e1.py`

Confirme que ele mantém estes requisitos:

- restartável;
- lock exclusivo;
- nunca executar E2;
- verificar hashes antes de cada execução;
- recusar rerun silencioso;
- em caso incompleto, parar e exigir `--retry-case <ID>`;
- arquivar tentativa anterior antes de retry;
- registrar eventos;
- registrar status global;
- registrar status individual;
- preservar stdout/stderr;
- calcular métricas após cada caso.

## Métricas obrigatórias por caso

Extrair pelo menos:

- FOPT_final;
- FWIT_final;
- FWPT_final;
- TIME final;
- WWIR solicitado por poço;
- WWIR realizado final por poço;
- WWIR realizado médio por poço;
- WBHP máximo por poço;
- tempo aproximado com WBHP >= 419,9 bar;
- número de passos com derating;
- volume de déficit requested-realized;
- hashes dos principais outputs.

Guardar em:

`cases/<ID>/metrics.json`

e consolidar um índice:

`P2_E1_RESULTADOS.csv`

com uma linha por caso.

Também produzir:

`P2_E1_REQUESTED_VS_REALIZED.csv`

com uma linha por caso-poço.

## Validações de integridade

Para cada caso, exigir:

- exit code 0;
- `End of simulation` no stdout;
- horizonte final = 3600 dias;
- TIME estritamente crescente;
- SMSPEC/UNSMRY/ESMRY presentes e não vazios;
- outputs principais presentes;
- inputs iguais aos hashes de staging;
- setpoints aplicados iguais à matriz;
- ID e role consistentes.

Não ajustar modelo, não fazer regressão e não escolher surrogate nesta execução.

Esta etapa é apenas **geração e auditoria dos dados físicos E1**.

## Proteção do teste reservado

O código pode ler a matriz completa para validar IDs, mas:

- não stagear P2R01–P2R08;
- não executar P2R01–P2R08;
- não criar resultados falsos/placeholder para E2;
- não usar nenhum histórico para substituir esses oito casos.

## Sequência de execução

No diretório:

`03_Modelo_Reduzido/P2_ARTIGO_20261022/`

executar, após revisão/preflight:

```bash
/usr/bin/python3 stage_p2_e1.py
/usr/bin/python3 run_p2_e1.py
/usr/bin/python3 consolidar_p2_e1.py
```

Se houver falha técnica em um caso, não reiniciar toda a campanha. Diagnosticar e, somente após corrigir a causa:

```bash
/usr/bin/python3 run_p2_e1.py --retry-case ID
```

Depois concluir com `consolidar_p2_e1.py`.

## Saídas finais esperadas

Ao terminar 12/12, os scripts devem produzir:

1. `P2_E1_RESULTADOS.csv`
2. `P2_E1_REQUESTED_VS_REALIZED.csv`
3. `P2_E1_FECHAMENTO.json`
4. `P2_E1_RELATORIO_EXECUCAO.md`
5. `status_p2_e1.json`
6. `events_p2_e1.jsonl`

O relatório deve informar, sem interpretar surrogate ainda:

- 12/12 completos ou quais falharam;
- FOPT e FWIT por caso;
- comparação simples com baseline;
- WBHP/derating observado;
- qualquer anomalia operacional;
- hashes/rastreabilidade;
- confirmação explícita de que P2-E2 permaneceu intacto.

## Git

Após conclusão bem-sucedida:

1. não versionar outputs binários pesados OPM já excluídos pelo `.gitignore`;
2. versionar scripts, CSVs/JSONs/MDs pequenos e recibos permitidos;
3. executar `git status`;
4. revisar o diff;
5. commit sugerido:

`Executa campanha física P2-E1 de 12 casos`

6. push para `origin main`.

Não alterar:
- artigo principal;
- P2-E2;
- hipóteses científicas;
- critérios de seleção dos surrogates;
- resultados A×B anteriores.

## Regra de parada

Depois de concluir e versionar P2-E1:

**PARE.**

Não calibre FOPT/FWIT automaticamente.
Não abra/excute E2.
Não rode LLM A/B.

Apresente ao Henrique apenas:
- status dos 12 casos;
- localização dos resultados;
- anomalias;
- commit gerado.

A próxima decisão científica será feita depois da revisão dos dados P2-E1.
