# RESUMO DA ETAPA 1

## 1. Resumo executivo

Etapa 1 concluída: 13/13 casos OPM, T=3600 dias. Seis resultados foram reutilizados e sete simulações concluíram em serviço local independente. Nenhum dos 35 casos seguintes foi executado. Os quatro controles omitidos históricos foram fixados corretamente; a realização física de INJECT1 varia sob pressão. Linear, quadrática aditiva e PWL foram ajustados como candidatos exploratórios. O desenho axial não identifica interações nem certifica ótimo físico. Parecer científico e recomendação final nas seções 7–11 e no anexo PARECER_CIENTIFICO.md.

## 2. Execução dos 13 casos

Tempo somado das 13 execuções canônicas: 1520.43 s (25,34 min); sete desta retomada: 863,21 s (14,39 min), além de preflights/extração. Campanha canônica completa distribuída entre 08:45 e09:59; essa janela inclui interrupções históricas e não é CPU útil. Nenhum caso completo reexecutado nesta rodada. C007, antes interrompido por concorrência, teve tentativa arquivada e um rerun bem-sucedido. Há quatro diretórios de tentativas anteriores preservados (C001/C007), além de quatro duplicatas históricas em outra campanha, excluídas da base canônica.

Falha recuperável da rodada: nohup não persistiu no host e não chegou a iniciar Flow. Corrigido com systemd-run --user. Um Flow/rank e CPU2, OMP1; comando nice -n 15. Serviço herdava nice15, levando a prioridade efetiva observada19 (mais conservadora), registrada explicitamente. C001–C004 históricos usaram2CPUs/OMP2/nice10 e não foram reexecutados apenas por isso.

Monitoramento por script: 289 amostras; RAM disponível mínima 1.865GiB; swap 2950.9–3774.1MiB; load1 máximo 4.385; zero pausas por pressão grave e zero intervalos>15s nos monitores canônicos. gnome-remote-desktop observado nas163 amostras da retomada. A presença do processo não comprova qualidade/latência da conexão.

Auditorias:1901/1901 verificações estruturais e1224/1224 checagens por releitura independente dos sumários. Término normal, hashes de inputs, horizonte e sequenciamento conferidos. Avisos de keywords unsupported/EXCEL e WELSPECS de restart preservados; não houve stderr nos casos finais.

## 3. Tabela consolidada

q em m³/d; acumulados em m³; WBHP em bar. Em todos os casos q1=q2=q4=q5 solicitados=79,5, exit0 e3600 dias. A coluna t/f é o maior tempo/fração individual ≥419,9bar; não é união dos intervalos entre poços.

|ID|q3|q6|q7|q8|FOPT|FWIT|FWPT|WBHPmáx|t≥419,9(d)|fração%|duração(s)|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|C001|70|70|70|70|499183.062|2149859.000|1650633.750|420.000|390|10.833|77.07|
|C002|59.5|70|70|70|498118.562|2113411.750|1615252.125|420.000|300|8.333|103.78|
|C003|79.5|70|70|70|500127.000|2182521.500|1682351.000|420.000|450|12.500|109.45|
|C004|100|70|70|70|502027.438|2251902.000|1749829.125|420.000|660|18.333|116.54|
|C005|70|59.5|70|70|497922.375|2114035.750|1616072.875|420.000|270|7.500|125.65|
|C006|70|79.5|70|70|500241.250|2181274.750|1680990.000|420.000|480|13.333|124.73|
|C007|70|100|70|70|501920.656|2243293.500|1741327.250|420.000|630|17.500|109.46|
|C008|70|70|59.5|70|497948.062|2113431.500|1615443.000|420.000|300|8.333|120.79|
|C009|70|70|79.5|70|500127.938|2181841.000|1681670.250|420.000|450|12.500|126.91|
|C010|70|70|100|70|502001.250|2246853.500|1744806.250|420.000|570|15.833|115.49|
|C011|70|70|70|59.5|497853.438|2113629.000|1615734.500|420.000|300|8.333|146.67|
|C012|70|70|70|79.5|500131.750|2180276.250|1680101.500|420.000|480|13.333|123.19|
|C013|70|70|70|100|501874.844|2239669.500|1737749.625|420.000|810|22.500|120.69|

Vazões realizadas finais e médias temporais dos oito poços, timestamps, paths e exit codes estão em resultados_casos.csv; mínimos/máximos e tempos por poço em resultados_pocos.csv. Séries preservadas separadamente.

## 4. Linear × curva × PWL

Todos usam exclusivamente os13 casos controlados no ajuste. Linear tem5coeficientes; quadrática aditiva e PWL têm9 e4graus de liberdade residuais. PWL usa hinge pré-especificado max(0,q−79,5) em cada eixo. Não houve otimização posterior de knot. Postos completos5/5,9/9,9/9; condições escaladas1,71;7,32;6,24.

## 5. MAE / MAE% / erro máximo / R² / resíduos

|Modelo|Avaliação|N|MAE(m³)|MAPE%|máximo%|R²|
|---|---|---:|---:|---:|---:|---:|
|Linear|Ajuste|13|112.6810|0.022550|0.044679|0.993796|
|Linear|LOO comum|9|160.2296|0.032108|0.057774|0.972363|
|Quadrática|Ajuste|13|21.8011|0.004363|0.011221|0.999704|
|Quadrática|LOO comum|9|94.5108|0.018954|0.038529|0.988718|
|PWL79,5|Ajuste|13|30.9414|0.006199|0.015053|0.999336|
|PWL79,5|LOO comum|9|105.5019|0.021142|0.039076|0.987157|

MAPE=100·média(|previsto−OPM|/|OPM|); R² usa a média do próprio conjunto avaliado. Resíduo=previsto−OPM. A comparação LOO comum tem9 IDs e exclui os quatro níveis100: a PWL perde posto ao remover seu único ponto alto de um eixo. Portanto seus4 folds não estimáveis não foram tratados como erro zero. LOO de13 casos existe para linear/quadrática; não comparar seu denominador13 diretamente com9 da PWL. Métricas completas e folds no JSON da análise.

Maiores resíduos de ajuste: linear C006 −223,504m³; quadrática C006 −56,132m³; PWL C012 +75,284m³. Nenhum outlier removido; com13 casos determinísticos não há base para estimar ruído experimental por replicatas ou atribuir causalidade a resíduos.

Teste reservado: nenhum usado nesta etapa. Cinco controles históricos expostos foram avaliados apenas como diagnóstico; R² negativos (−1,748;−1,239;−8,923 para linear/quadrática/PWL), apesar de erros percentuais pequenos sobre FOPT total. Não são teste cego, não atestam ótimo ou generalização; conferir cobertura conjunta no parecer.

## 6. WBHP e vazões realizadas

WBHP máximo amostrado=420bar em todos os casos; pressões ativam redução de vazões. Tempo/fração por endpoint direito dos report steps é aproximado, não duração contínua exata. Maiores frações individuais ≥419,9bar:7,5%–22,5% (270–810dias). Déficit instantâneo máximo29,816m³/d em C013/INJECT8.

INJECT1 solicitado79,5, média realizada77,452–79,249m³/d. INJECT2/4/5 mantiveram79,5 na média reportada. Nos quatro pontos altos100, médias realizadas q3=99,873;q6=97,196;q7=98,368;q8=95,744. Déficit nativo de FWIT contra total solicitado×3600 varia964,25–21130,50m³. A quadratura de WWIR não foi confundida com cumulativo nativo FWIT.

Fronteiras ainda pouco cobertas: total campo observado587,5–628 versus556–636 factível; combinações simultâneas de controles não amostradas. Efeitos dos controles solicitados incluem o controle operacional de pressão e acoplamento do reservatório.

As três famílias são crescentes em cada eixo no intervalo 59,5–100; quadrática e PWL têm retornos marginais decrescentes. Isso é compatibilidade qualitativa no domínio observado, sem prova de aditividade ou ótimo. Derivadas verificadas em retomada_20261019/consistencia_forma.json.

## 7. Confundimento removido?

**Sim, para os controles solicitados no desenho local.** INJECT1/2/4/5 foram fixados em79,5 em todos os schedules; não há redistribuição programada desses omitidos. **Não há isolamento hidráulico:** INJECT1 realiza menos sob pressão e outras trajetórias respondem ao acoplamento. Pressão e realização são mediadores endógenos, não evidência automática de confundimento exógeno remanescente. Total e localização não foram separados a total constante nesta etapa.

## 8. Validade das quatro variáveis

**Indeterminada globalmente.** Os13 casos foram informativos para efeitos principais e curvatura local condicionados ao mesmo deck, estado inicial, horizonte e política fixa. Não identificam interações: produtos de desvios de dois eixos são sempre zero no desenho axial. Nenhuma família foi validada globalmente nem demonstrou ótimo físico. A quadrática é melhor referência diagnóstica provisória; não foi promovida ao benchmark.

## 9. Avaliação do knot79,5

**Indeterminado como limiar físico; defensável como parametrização exploratória pré-especificada.** Há só um nível estritamente acima do knot por eixo. Os quatro folds que retiram100 perdem posto da PWL, e resíduos altos praticamente nulos decorrem desse suporte exclusivo. Não há evidência para escolher novas posições agora; há evidência para reforçar suporte das hinges. Comparar knots/curvas em calibração/CV e congelar antes do teste reservado.

## 10. Recomendação para os35 casos

**Manter** os31 setpoints já planejados e quatro slots adaptativos. O desenho futuro já contém12 contrastes de pares,11 vértices e8 testes reservados; aborda as lacunas que a Etapa1 deliberadamente deixa abertas. Não reduzir nem redesenhar integralmente sem evidência estrutural. Após diagnosticar a matriz ampliada, direcionar os4 adaptativos a níveis altos/transições com pouca redundância. Nenhum setpoint foi alterado nesta rodada e nenhum dos35 foi executado.

Faltam combinações conjuntas, redistribuição a total fixo, fronteiras556/636 e vizinhanças hidráulicas;24dos31 pontos futuros estão fora do fecho convexo atual. Os5 externos históricos são nominais viáveis no domínio de planejamento e total636, mas todos extrapolam conjuntamente o fecho OFAT. Não equivalem a teste de interpolação. Erro percentual sobre produção total pode esconder erro relevante para ordenar políticas: nesses5, FOPT varia apenas142,75m³. Consulte o parecer científico para todas as nove respostas e ressalvas de validação física.

## 11. [DECISÃO HC] — pendentes, não bloqueiam o encerramento dos13

|Pergunta|Opção A|Opção B|Recomendação técnica|Consequência|
|---|---|---|---|---|
|Como continuar após os13?|Manter31base+4 adaptativos e aprovar uma próxima tranche específica|Reduzir/redesenhar integralmente agora|A|Preserva testes previstos; todos os35 seguem bloqueados até autorização explícita de execução.|
|Qual status da PWL79,5?|Candidata provisória, comparada à quadrática e com suporte alto reforçado|Congelar como modelo físico validado agora|A|Não muda benchmark nem manuscrito; evita interpretar posto/ajuste como validação.|
|Como julgar erro futuro?|Tolerância absoluta e erro em diferenças/ordenação entre políticas, além de critérios de pressão/déficit|Usar somente percentual sobre FOPT total|A|HC precisa escolher valores e margens antes da avaliação confirmatória; nenhum limiar foi inventado.|

## 12. [AÇÃO HC]

Nenhuma ação técnica manual é necessária para concluir esta etapa. Permanecem apenas as decisões científicas e eventual autorização futura acima; nenhuma senha, sudo ou correção manual solicitada.

## 13. Arquivos alterados/criados

- Consolidados: resultados_casos.csv, resultados_pocos.csv, series_campo.csv, series_pocos.csv, fontes_sha256.csv e verificacao_extracao.json.
- Outputs/logs finais de C007–C013; tentativa anterior de C007 preservada em attempts/. C001–C006 preservados sem rerun.
- Supervisor infra/run_stage1.py e documentação; scripts persistentes, logs, recibos de prioridade e inventário da campanha concorrente na pasta retomada_20261019/.
- Análise linear/quadrática/PWL, coeficientes, folds e resíduos em analise_gauss/; auditorias em auditoria_popper/; verificação final e parecer científico em retomada_20261019/.
- RESUMO_ETAPA1.md, checklist_etapa1.csv, manifesto_proveniencia_etapa1.json; snapshots anteriores em retomada_20261019/evidencia_anterior/.
- Três documentos de contexto/decisões/metodologia do Obsidian receberam atualização datada. Manuscrito principal e referências históricas não foram alterados.
- Planilha existente: somente evidências/dependências/próximas ações de EGG-03, MOD-03 e MOD-04; status e demais células preservados. Validação e leitura posterior por API; sem certificação visual de renderização Google.

## 14. Sincronização

Drive: **Sim**. Script solicitado iniciado em19/10/2026 às10:05:09−03:00, exit0. Verificação por tamanhos, unidirecional: **352arquivos, exit0** (campanha e3documentos Obsidian). Planilha: **Sim**, alterações materiais lidas após escrita. Recibo em retomada_20261019/sync_receipt.json. Rejeição automática inicial de upload amplo resolvida por verificações e nova aprovação; sem bloqueio restante. Cópia preserva extras remotos históricos. Verificação não foi checksum integral remoto.

## Eficiência de uso do Codex


Classificação: **Aceitável**.

| Item | Início | Final |
|---|---|---|
| Modelo/reasoning principal | Modelo atual da sessão; identidade/reasoning não expostos por ferramenta de status | Mantido; sem troca automática no processo principal |
| Revisão científica delegada | Não iniciada | GPT-6.1 Sol, medium, somente parecer final |
| Contexto restante | Não exposto | Não exposto |
| Limite5h / semanal / créditos | Não expostos | Não expostos |

Não há ferramenta `/status` nesta sessão; não foram inventadas leituras de quotas ou créditos. Não foi selecionado Astra nesta rodada. A troca do modelo principal para Luna/low não estava disponível; seguiu-se a exceção autorizada pelo usuário. Uma única revisão final foi delegada a Sol/medium conforme política explícita; não houve delegação de monitoramento.

- Sete simulações completaram por serviço de usuário, sem supervisão por caso da LLM. Seis resultados completos foram reutilizados; zero reruns de casos completos.
- Aproximadamente70–90 chamadas de ferramentas no total, incluindo cerca20esperas passivas curtas; estimativa, não telemetria de faturamento. Houve poucas consultas espaçadas ao marcador do serviço, cerca5durante execução; nenhum acompanhamento contínuo por caso. Scripts fizeram289amostras de recursos da campanha canônica; isso não representa289interações da LLM.
- Runner local: validação de inputs, lock/ausência global de Flow, execução sequencial, retomada/arquivo de tentativa, proteção de RAM/swap, monitoramento remoto e logs. Pós-processamento local: extração13 casos/104 poços, ajuste3modelos, folds CV, resíduos, duas auditorias, consolidação física e manifesto.
- Desperdício detectado: nohup encerrou antes do início e a falta de verificação imediata atrasou a correção; leitura ampla de contexto/habilidade não aplicável e resposta de planilha inicialmente extensa; esperas passivas segmentadas. Nenhuma simulação foi consumida por esses erros de lançamento. Quatro duplicatas de campanha concorrente eram anteriores à rodada e foram apenas inventariadas.

1. A política economizou uso? Provavelmente reduziu a análise repetida por caso; os7 casos correram automaticamente. Não há medição quantitativa comparável de tokens/créditos antes/depois.
2. Onde houve desperdício? Inicialização não verificada prontamente, leituras amplas e espera segmentada. Não atribuir o tempo ocioso da LLM a tempo de cálculo científico.
3. Tornar permanentes: serviço de usuário com verificação imediata de PID/log; comando único retomar→extrair→auditar→analisar; recibo de conclusão e somente então retorno à LLM; respostas resumidas das ferramentas de planilha.
4. Política de modelos: aplicada parcialmente. Execução mecânica manteve modelo principal disponível; Sol/medium foi usado exclusivamente na revisão científica final. Sem medição de custo não se afirma economia do roteamento.
5. Próxima etapa: Luna/low para operação/parsing; Luna/medium apenas no diagnóstico difícil; Sol/medium para decisão científica final, conforme instrução HC.
6. AGENTS.md não existe no projeto nem no diretório pai consultado. Recomenda-se criar instruções operacionais compactas: serviço persistente,1Flow/CPU/OMP, nice definido em apenas um lugar (serviço sem Nice=15 extra), lock global, verificação de início, hashes, limite explícito de13e bloqueio dos35, pós-processamento em lote e marcador de conclusão. Não foi criado um arquivo de regras permanentes sem revisão.

Economia qualitativa frente a fluxo de acompanhamento de cada caso: potencialmente relevante na parte repetitiva, mas não quantificável; esta rodada teve margem clara para melhorar lançamento, leituras e espera. O modelo/reasoning da revisão foi adequado à interpretação integrada e às ressalvas de identificação/CV; não há evidência de que um modelo mais caro tenha sido necessário na execução mecânica.
