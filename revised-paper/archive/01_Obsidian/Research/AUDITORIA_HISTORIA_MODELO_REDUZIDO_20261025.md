# Auditoria da História do Modelo Reduzido — P1 → P2

Data: 2026-10-25
Finalidade: rastreabilidade metodológica para artigo e futura dissertação.
Status: registro histórico; não representa automaticamente a redação final do artigo ou da dissertação.

Links relacionados:
- [[00_CONTEXTO_PESQUISA]]
- [[01_DECISOES_E_PENDENCIAS]]
- [[RMSE_RASTREABILIDADE]]
- [[BENCHMARK_P2_ARTIGO]]
- [[P2_E3_DERATING]]

---

## Síntese da auditoria

A auditoria confirma uma evolução em quatro fases: proxy exploratório inicial, benchmark P1 controlado, surrogate direto P2 e arquitetura P2 em duas camadas. A Seção 3.2 do manuscrito comprime etapas metodologicamente diferentes e pode induzir interpretações incorretas sobre os 51 casos, a validação física e a transição para a P2 v3.

## Problemas estruturais

1. A Seção 3.2 salta diretamente do deck OPM para “um conjunto de 51 casos e um modelo reduzido em duas camadas”. Esses 51 casos não constituíram um conjunto homogêneo de treinamento:
   - 39 casos foram usados na calibração/seleção;
   - 12 casos E3 foram usados como desenvolvimento;
   - somente após a seleção ocorreu o reajuste final com 51 casos.

Isso está explicitado no congelamento da arquitetura P2:
03_Modelo_Reduzido/P2_ARTIGO_20261022/P2_ARQUITETURA_CONGELAMENTO_CANDIDATA_20261022.md

e no JSON dos modelos da Camada 2:
03_Modelo_Reduzido/P2_ARTIGO_20261022/P2_CAMADA2_MODELOS.json

2. A seção não distingue o precursor P1, de quatro variáveis e uma única resposta, da arquitetura P2 final, com sete decisões, duas respostas e camada intermediária de realização. Essa distinção é importante porque P1 e P2 respondem a problemas metodológicos diferentes.

3. A história de seleção está ausente: o primeiro surrogate direto P2 foi selecionado com 52 casos, mas teve forte degradação no conjunto E2. A arquitetura em duas camadas surgiu depois dessa constatação; não foi a primeira formulação testada.

4. Para auditabilidade, devem ser distinguidas:
   - geração de dados físicos no OPM;
   - seleção e avaliação do surrogate contínuo;
   - transformação do surrogate em formulação PWL/MILP;
   - correções semânticas v1→v2→v3;
   - validação física anterior à v3.

## Reconstrução cronológica

### 1. Proxy exploratório inicial

Foram reunidos 122 cenários, divididos deterministicamente em 97 de calibração e 25 de teste. O proxy utilizava somente INJECT3/6/7/8.

Em 121 dos 122 cenários, pelo menos um dos injetores posteriormente considerados fixos também variava. Assim, o modelo 4D podia incorporar efeitos confundidos.

Fonte principal:
03_Modelo_Reduzido/rodada_noturna/LEIA_ME_DATASET.md

O script histórico denominado como MILP utilizava scipy.optimize.linprog, variáveis contínuas e epígrafo PWL. Portanto, o nome histórico do arquivo não demonstra, por si só, uso de variáveis inteiras ou SOS2.

### 2. P1 — Etapa 1

Foram concluídos 13/13 casos em 3600 dias, com INJECT1/2/4/5 solicitados fixos em 79,5 Sm³/d.

O desenho axial permitia estudar efeitos principais, mas não interações.

Foram comparadas as famílias:
- linear;
- quadrática aditiva;
- PWL79,5.

A quadrática apresentou menor erro LOO comum na Etapa 1, mas não foi promovida imediatamente a benchmark.

O valor 79,5 utilizado como hinge foi pré-especificado; não foi estimado como um limiar físico do reservatório.

Fonte:
03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA1_20261019/RESUMO_ETAPA1.md

### 3. P1 — Etapa 2

Foram completados 35/35 casos adicionais.

A seleção empregou 40 casos.

C037–C044 permaneceram reservados e não participaram:
- do ajuste;
- da escolha da família;
- da escolha dos knots.

A PWL aditiva com hinge em 79,5 obteve RMSE LOO de 165,51 Sm³, contra 176,84 Sm³ da quadrática aditiva.

Modelos com interações apresentaram desempenho inferior na validação cruzada utilizada para seleção.

Fonte:
03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/ANALISE_ETAPA2.md

### 4. Teste reservado P1

A PWL79,5 apresentou RMSE reservado de 193,48 Sm³.

Uma família mais complexa apresentou RMSE de 143,11 Sm³ no conjunto reservado, mas não foi promovida retrospectivamente porque havia apresentado desempenho inferior durante a validação cruzada utilizada para seleção.

Fonte:
03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/VALIDACAO_TESTE_RESERVADO.md

### 5. Motivação do P2

O P1 terminou no vetor-base e não forneceu um benchmark decisório suficientemente forte.

O P2 ampliou o problema para INJECT2–INJECT8, manteve INJECT1 fixo e introduziu FOPT e FWIT em uma formulação ε-constraint.

Fonte:
01_Obsidian/Research/BENCHMARK_P2_ARTIGO.md

### 6. Primeiro surrogate direto P2

O modelo direto foi ajustado com 52 casos:
- 13 da Etapa 1;
- 27 da Etapa 2;
- 12 P2-E1.

A família quadrática 7D foi selecionada para FOPT e FWIT.

RMSE LOO:
- FOPT = 182,067 Sm³;
- FWIT = 1.994,346 Sm³.

Fonte:
03_Modelo_Reduzido/P2_ARTIGO_20261022/P2_SURROGATES_RELATORIO.md

### 7. Avaliação E2

Sem reajuste, o conjunto E2 apresentou:
- RMSE FOPT = 791,605 Sm³;
- RMSE FWIT = 8.948,462 Sm³.

Ambos apresentaram viés positivo.

Fonte:
03_Modelo_Reduzido/P2_ARTIGO_20261022/P2_E2_RELATORIO.md

### 8. Evolução para arquitetura em duas camadas

A sequência documental E2→E3→Camada 1→Camada 2 sustenta fortemente que a degradação observada em E2, juntamente com a diferença entre vazão solicitada e vazão realizada, motivou metodologicamente a arquitetura:

q → r → (FOPT, FWIT)

Essa relação deve permanecer classificada como inferência fortemente sustentada pela documentação, evitando apresentar causalidade mais forte do que aquela registrada nos artefatos.

### 9. Arquitetura final P2

A seleção utilizou 39 casos.

O conjunto E3 continha 12 casos de desenvolvimento.

Somente depois da seleção foi realizado o refit utilizando os 51 casos:

39 + 12 = 51.

Modelos da Camada 2:
- FOPT: linear_8d_plus_total2;
- FWIT: total_real_linear.

Fontes:
03_Modelo_Reduzido/P2_ARTIGO_20261022/P2_ARQUITETURA_CONGELAMENTO_CANDIDATA_20261022.md

03_Modelo_Reduzido/P2_ARTIGO_20261022/P2_CAMADA2_MODELOS.json

### 10. Desempenho E3 e conflito de RMSE

O registro reproduzível da Camada 2 informa:

RMSE end-to-end FOPT E3 = 211,500700 Sm³.

O baseline direto era:

692,382229 Sm³.

Para FWIT, o caminho oficial congelado registra:

12.234,978 Sm³.

Entretanto, CODEX_HANDOFF_20261022.md registra 223,412672 Sm³ para o RMSE FOPT E3.

Esse valor entra em conflito com os artefatos reproduzíveis, que registram 211,500700 Sm³.

Não foi localizada uma tabela de predições que sustente 223,412672 Sm³.

Portanto:

- 211,500700 Sm³ = valor sustentado pelos artefatos reproduzíveis;
- 223,412672 Sm³ = origem não determinada;
- não apagar o valor conflitante do histórico;
- não utilizar 223,412672 no manuscrito até que sua origem seja demonstrada.

Fontes:
03_Modelo_Reduzido/P2_ARTIGO_20261022/P2_CAMADA2_MODELOS.json
03_Modelo_Reduzido/P2_ARTIGO_20261022/P2_CAMADA2_RELATORIO.md
00_Hub/CODEX_HANDOFF_20261022.md

### 11. Alternativa FWIT

Existe um pipeline alternativo com RMSE E3 de 5.360,723 Sm³, mas ele foi classificado como histórico/superado e não integra a arquitetura oficial congelada.

Não promover esse resultado para arquitetura final.

Fonte:
03_Modelo_Reduzido/P2_ARTIGO_20261022/P2_FWIT_END_TO_END_RESULTADO.json

### 12. Avaliação E4

Sobre oito casos existentes, o surrogate contínuo apresentou:
- RMSE FOPT = 457,270 Sm³;
- RMSE FWIT = 7.459,300 Sm³.

O erro PWL versus surrogate contínuo para FOPT foi:

8,742 Sm³.

Naquele momento, a camada de políticas ainda estava bloqueada.

Fonte:
03_Modelo_Reduzido/P2_ARTIGO_20261022/P2_E4_RELATORIO_FORMAL.md

### 13. Validação física P1–P5 anterior à v3

Cinco políticas foram executadas no OPM.

A ordenação de FOPT:

P1 < P2 < P3 < P4 < P5

foi preservada.

RMSEs agregados:
- FOPT = 5.661,882 Sm³;
- FWIT = 16.330,924 Sm³;
- R = 10,611 Sm³/d.

Fonte:
03_Modelo_Reduzido/P2_ARTIGO_20261022/VALIDACAO_OPM_P1_P5_20261023/GATE_FECHAMENTO_VALIDACAO_P2_20261023.md

IMPORTANTE:
essa validação física ocorreu antes da correção semântica v3.

A campanha física anterior validou uma referência em que P4 possuía FOPT previsto de 509.001,322 Sm³.

Após a correção semântica v3, P4 passou a apresentar FOPT de 509.075,025 Sm³.

Não foi localizada evidência de nova execução OPM específica para essa P4 corrigida.

Portanto, não afirmar que a P4 v3 foi novamente validada no OPM sem nova evidência.

### 14. Correções v1 → v2 → v3

v1:
- omitiu a normalização de FOPT.

v2:
- corrigiu a normalização;
- manteve ambiguidade sobre o papel de deficit_bounds.

v3:
- declarou deficit_bounds apenas como limites auxiliares para Big-M;
- fechou semanticamente o conjunto factível.

Fontes:
05_Experimentos_LLM/P2_V3_20261023/HISTORICO_V1_V2_V3.md
05_Experimentos_LLM/P2_V3_20261023/shared/problema_p2_public.json

### 15. Referência matemática v3

As cinco políticas foram resolvidas com status ótimo e gap zero.

A correção v3 modificou somente P4 em relação à referência v2.

Gap zero deve ser descrito como ótimo global do MILP formulado, e não como ótimo físico do reservatório.

Fonte:
05_Experimentos_LLM/P2_V3_20261023/GATE_P2_V3_RELATORIO.md

## Proveniência do deck

Os artefatos de campanha repetem o SHA-256:

21b8030d...f36

para o deck utilizado.

A documentação posterior registra que esse hash também foi obtido para o arquivo extraído da distribuição pública Equinor/FlowNet.

Entretanto, a auditoria offline não localizou o tarball público preservado ou recibo bruto separado contendo comando de download, revisão externa e cálculo dos hashes.

Portanto:

- a identidade interna do deck entre campanhas está diretamente comprovada pelos manifestos;
- a identidade com a distribuição pública está documentada como verificada posteriormente;
- a repetição independente dessa comparação externa não foi realizada nesta auditoria.

## Pontos ainda não determinados

1. Origem exata de 223,412672 Sm³ presente no handoff.
2. Existência de validação OPM específica da política P4 recalculada na v3.
3. Resultado RBF que possa ser tratado como modelo confirmado/promovido.
4. Recibos de invocação para todas as materializações históricas.
5. Número consolidado de cenários únicos e execuções OPM ao longo de todo o desenvolvimento.

## Ordem de grandeza das simulações

Os artefatos demonstram sucessivas campanhas exploratórias, de calibração, desenvolvimento e avaliação, envolvendo centenas de execuções/casos ao longo do desenvolvimento.

Neste momento, evitar afirmar que “669 cenários únicos” foram utilizados, pois o levantamento histórico de sumários/execuções ainda não foi consolidado em uma contagem inequívoca de cenários únicos.

Para o artigo, uma formulação segura é:

“A construção do modelo reduzido foi precedida por sucessivas campanhas exploratórias e de refinamento no OPM Flow, envolvendo centenas de execuções ao longo do desenvolvimento.”

A arquitetura final foi:
- selecionada/calibrada com 39 casos;
- avaliada em 12 casos E3;
- reajustada posteriormente com os 51 casos disponíveis.

## Distinções terminológicas importantes

Reservar:
- “simulado” ou “obtido no OPM” para saídas físicas do simulador;
- “predito” ou “modelado” para r, FOPT e FWIT produzidos pelo surrogate.

Diferenciar sempre:
1. surrogate contínuo versus OPM;
2. PWL versus surrogate contínuo;
3. política MILP versus validação física.

Não transferir automaticamente para o P2 o significado do hinge 79,5 utilizado no P1.

Na arquitetura final, 79,5 também aparece como valor fixo de INJECT1 e nos domínios, mas não representa um limite físico universal do Egg Model.

## Estrutura recomendada para futura dissertação

A história metodológica pode ser organizada como:

1. referência física e proveniência do Egg Model;
2. campanhas exploratórias;
3. precursor P1;
4. ampliação para P2;
5. surrogate direto;
6. avaliação E2 e identificação das limitações;
7. arquitetura q→r→(FOPT,FWIT);
8. seleção 39 + desenvolvimento E3 12;
9. refit final com 51;
10. avaliação E4;
11. transformação PWL/SOS2;
12. construção das políticas;
13. validação física no OPM;
14. evolução semântica P2 v1→v2→v3;
15. experimento LLM A×B.

## Decisões ainda necessárias

Para o artigo/dissertação, decidir explicitamente:

1. quanto da história P1→P2 ficará no corpo do artigo e quanto ficará para dissertação/suplemento;
2. se 223,412672 será formalmente marcado como valor histórico superado pelo valor reproduzível 211,500700;
3. como descrever a validação física anterior à correção semântica v3;
4. se será criado recibo bruto adicional da verificação de proveniência Equinor/FlowNet;
5. se será feita uma consolidação definitiva do número de cenários únicos/execuções OPM.
