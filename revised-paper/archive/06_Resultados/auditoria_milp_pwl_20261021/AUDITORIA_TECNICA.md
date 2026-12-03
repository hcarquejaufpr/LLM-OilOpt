# Auditoria técnica do MILP-PWL e das 16 sessões confirmatórias

Data: 21/10/2026. Escopo: somente artefatos existentes; nenhum solver, LLM ou OPM foi executado nesta auditoria. Os arquivos oficiais e o manuscrito não foram alterados. A mensagem de solicitação terminou em “Se SIM:”; a verificação da execução OPM foi completada com as evidências disponíveis.

## 1. Respostas centrais

1. **O MILP-PWL vigente não demonstrou ganho físico de FOPT sobre a exploração.** O ótimo previsto é o vetor de oito setpoints de 79,5 Sm³/d, já executado como `manual17/s00_base` e `resultados/egg-baseline`. Seu FOPT OPM é **502.965,625 Sm³**, enquanto a PWL prevê **503.420,738 Sm³**. A diferença de 455,113 Sm³ é erro de previsão neste vetor, não ganho de produção. A exploração ampla encontrou **510.793,6875 Sm³** sob outra política dos poços fixos; esta política está fora do problema congelado.
2. **Há um trade-off físico relevante fora do escopo do MILP vigente.** O melhor histórico amplo produziu 7.828,0625 Sm³ (+1,5564%) mais óleo que o caso-base com a mesma capacidade solicitada de 636 Sm³/d e 61.631,25 Sm³ (−2,7120%) menos água injetada acumulada. Ocorreu mais proximidade/derating de WBHP nos injetores de alta vazão. O modelo congelado não pode alcançar esse vetor porque mantém INJECT2/4/5 em 79,5 e limita q6≤118,35 e q8≤112,5.
3. **A e B chegaram às mesmas decisões ótimas, além da mesma validade matemática:** 8/8 vetores pareados idênticos e 8/8 valores objetivos idênticos na precisão decimal registrada nos JSONs finais. Não há diferença de tolerância nas decisões finais. As 16 soluções têm gap 0. Os primeiros checkpoints também foram semanticamente válidos; o gap inicial de CF02-A era positivo e foi zerado na entrega final.
4. **A contribuição LLM demonstrada é de tradução e produção de artefatos matemáticos executáveis e auditáveis para um problema já especificado.** Não há evidência de descoberta de política superior ou de correção física adicional pela LLM. O tratamento B gerou mais rastreabilidade explícita (mapa R01–R10 em 6/8; sequência TDD red→green em 4/8), mas A e B tiveram 8/8 formulações válidas, zero erros/correções de conteúdo e B foi descritivamente mais lento em 7/8 pares. Esse resultado se limita ao problema e às oito replicações congeladas.

## 2. Universo, proveniência e comparabilidade

A tabela completa [cenarios_reconstruidos.csv](cenarios_reconstruidos.csv) tem **717 registros de fonte**: 669 cenários históricos agrupados por `grupo/cenario` em `resumo_wbhp_cenarios.csv` (666 completos em T=3600, três incompletos em T=120/180/510) e 48 casos controlados (13 Etapa 1 e 35 Etapa 2). O mesmo vetor histórico pode aparecer em mais de uma fonte: os registros são de fonte, não 717 políticas independentes. Três execuções incompletas têm FOPT/FWIT acumulados muito baixos e foram excluídas dos rankings e da fronteira. A média amostral/temporal de WWIR realizada só está preenchida quando uma fonte agregada a informa; para todos há `Qtotal_FWIT_over_T=FWIT_final/T`, uma vazão média **equivalente por acumulado**, não uma observação instantânea. `FWIT_final` nativo é a medida confiável de água acumulada. O script [reconstruir_cenarios.py](reconstruir_cenarios.py) recompõe os CSVs apenas lendo arquivos locais.

**Universos distintos:**

- **Exploração histórica ampla:** 666 cenários completos, em geral com INJECT2/4/5 diferentes de 79,5. Serve para oportunidade operacional, não para afirmar falha do solver no domínio congelado.
- **Campanha controlada:** 48 casos válidos, quatro injetores fixos em 79,5, capacidade ≤636 e T=3600. C037–C044 são teste reservado e foram usados aqui apenas para avaliação ex post, nunca para escolher família, coeficientes ou knot. O maior FOPT controlado é C038 (502.958,84375 Sm³); entre os 40 permitidos de calibração é A1 (502.538,375 Sm³).
- **MILP vigente:** objetivo previsto pela PWL aditiva congelada, não FOPT simulado. Seu vetor coincide com o caso-base histórico, que é a observação física apropriada para avaliar a decisão.

| Cenário e papel | q3/q6/q7/q8 solicitados (Sm³/d) | Qcontrol / Qtotal solicitados (Sm³/d) | FOPT OPM (Sm³) | FWIT OPM (Sm³) | WBHP máximo / proximidade de 420 bar | Realização e derating |
|---|---|---:|---:|---:|---|---|
| `manual17/s00_base`, base e ótimo físico do vetor MILP | 79,5 / 79,5 / 79,5 / 79,5 | 318 / 636 | 502.965,625 | 2.272.558,00 | 420; soma de 61 amostras ≥419,9 entre os oito poços | INJECT1/6/8 tiveram 21/14/18 amostras abaixo do setpoint; médias WWIR por poço na fonte histórica |
| `egg-ml2-broad-search/q3_99p5_q6_124p5_q7_104p5_q8_124p5`, maior FOPT histórico completo | 99,5 / 124,5 / 104,5 / 124,5 | 453 / 636 | 510.793,6875 | 2.210.926,75 | 420; soma de 115 amostras ≥419,9 | INJECT1/6/7/8 com 20/32/20/40 amostras abaixo; média total WWIR≈614,122 Sm³/d |
| `egg-ml2-broad-search/q3_79p5_q6_104p5_q7_134p5_q8_134p5`, menor FWIT histórico completo | 79,5 / 104,5 / 134,5 / 134,5 | 453 / 636 | 510.234,34375 | 2.197.160,25 | 420; soma de 123 amostras ≥419,9 | INJECT1/6/7/8 com 14/22/33/49 amostras abaixo |
| C026, menor FWIT controlado | 59,5 / 59,5 / 59,5 / 59,5 | 238 / 556 | 493.959,34375 | 2.001.555,125 | 419,142; sem poço com derating registrado | média realizada total 556 Sm³/d |
| A1, maior FOPT de calibração controlada | 115 / 59,5 / 70 / 70 | 314,5 / 632,5 | 502.538,375 | 2.266.851,50 | 420 | INJECT1/3/8 com derating; média realizada total 629,708 Sm³/d |
| C038, maior FOPT controlado, **reservado** | 76 / 80 / 84 / 78 | 318 / 636 | 502.958,84375 | 2.272.103,50 | 420 | INJECT1/6/7/8 com derating; média realizada total 631,173 Sm³/d |

Nos dois melhores cenários históricos amplos, os poços fixos do MILP **não** estão fixos: INJECT1=79,5 e INJECT2/4/5=34,5 Sm³/d. `Qcontrol` maior compensa a redução nesses três poços. A capacidade total solicitada é 636 nos três cenários históricos da tabela. Os contadores de pressão são **somas de amostras por poço**, não duração contínua nem união temporal do campo. O OPM reduziu a injeção efetiva sob o limite; os valores solicitados não devem ser confundidos com WWIR realizada.

Na fronteira empírica FOPT máximo × FWIT mínimo dos **666 cenários históricos completos**, há 13 políticas não dominadas, todas do conjunto `egg-ml2-broad-search`. Elas vão do menor FWIT (2.197.160,25; FOPT 510.234,34375) ao maior FOPT (510.793,6875; FWIT 2.210.926,75). O cenário de menor água sacrifica 559,34375 Sm³ de FOPT e poupa 13.766,50 Sm³ de água frente ao maior FOPT. Todos esses pontos alteram os injetores fixos do MILP vigente; seus q6/q8 também podem exceder os limites da PWL. Na campanha controlada, C026 é o extremo de menor água, e C038 o extremo de maior FOPT; há 19 pontos não dominados entre os 48 quando se usam FOPT e FWIT nativos. Os 32 registros da fronteira estão em [fronteiras_pareto.csv](fronteiras_pareto.csv). Não se deve tratar a fronteira observada como fronteira física global.

## 3. Ótimo matemático vigente

Fonte: [REFERENCIA_CONGELADA.md](../../05_Experimentos_LLM/PILOTO_AB_20261019/REFERENCIA_CONGELADA.md), [problema.json](../../05_Experimentos_LLM/PILOTO_AB_20261019/shared/problema.json) e soluções finais [sessoes_confirmatorias.csv](sessoes_confirmatorias.csv).

| q3 | q6 | q7 | q8 | Qcontrol | Qtotal | FOPT previsto | Solver/gap |
|---:|---:|---:|---:|---:|---:|---:|---|
| 79,5 | 79,5 | 79,5 | 79,5 | 318 | 636 | 503.420,7376189286 | HiGHS, ótimo/0 |

A desigualdade de capacidade é ativa, com 100% dos 636 Sm³/d solicitados e folga zero. Os quatro q coincidem com o hinge 79,5; limites inferiores/superiores não são ativos. Cada solução registra λ=(0,1,0) para os quatro eixos e `segment_by_well=(1,0)`: há ambiguidade representacional na escolha do segmento junto ao knot, mas **não há segundo vetor de decisão ótimo**. WBHP não é restrição MILP e não se deve atribuir a ela uma folga do solver.

Com os coeficientes congelados, as inclinações por unidade de q abaixo do hinge são respectivamente **100,612; 123,595; 116,135; 118,362 Sm³/(Sm³/d)** para q3/6/7/8. Acima são **103,429; 77,679; 85,069; 79,956**. Todas são positivas; qualquer política que deixe capacidade ociosa pode aumentar FOPT até encontrar o hinge ou o limite. No vetor de quatro hinges, qualquer redistribuição que eleve um controle e reduza outro perde FOPT: se q3 recebe, a inclinação acima (103,429) é inferior à menor inclinação doadora de outro eixo (116,135 em q7); se outro eixo recebe, a maior inclinação acima (85,069 em q7) é inferior à menor inclinação doadora possível (100,612 em q3). Logo, toda troca entre eixos tem perda estrita. Isso demonstra unicidade do vetor no domínio PWL aditivo; o binário do knot pode variar sem mudar a política.

## 4. As 16 entregas finais

Fonte de cada linha: `05_Experimentos_LLM/CAMPANHA_CONFIRMATORIA_20261019/runs/<run>/solution.json`, transcrição reproduzível em [sessoes_confirmatorias.csv](sessoes_confirmatorias.csv). Qinj = solicitado total; FOPT = **previsto pela PWL**, em Sm³. `optimal` e `Optimal` diferem só em capitalização textual.

| Par | Condição | INJ3 | INJ6 | INJ7 | INJ8 | Qinj | FOPT previsto | status | gap |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|
| CF01 | A | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | optimal | 0 |
| CF01 | B | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | optimal | 0 |
| CF02 | A | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | Optimal | 0 |
| CF02 | B | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | optimal | 0 |
| CF03 | A | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | Optimal | 0 |
| CF03 | B | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | optimal | 0 |
| CF04 | A | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | optimal | 0 |
| CF04 | B | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | optimal | 0 |
| CF05 | A | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | optimal | 0 |
| CF05 | B | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | optimal | 0 |
| CF06 | A | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | optimal | 0 |
| CF06 | B | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | optimal | 0 |
| CF07 | A | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | Optimal | 0 |
| CF07 | B | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | optimal | 0 |
| CF08 | A | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | optimal | 0 |
| CF08 | B | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 503.420,737619 | optimal | 0 |

Os quatro λ=(0,1,0), capacidade ativa e segmento declarado `(1,0)` também coincidem em todas as 16. Não houve formulação semanticamente válida entre as entregas finais que levasse a decisão diferente. O relatório [AUDITORIA_FINAL_CONFIRMATORIA.md](../../05_Experimentos_LLM/CAMPANHA_CONFIRMATORIA_20261019/AUDITORIA_FINAL_CONFIRMATORIA.md) documenta o rerun técnico de CF06-B antes de abrir thread, os 144/144 invariantes e as falhas literais de schema/status separadas da validade semântica.

## 5. Comparações quantitativas sem misturar previsão e OPM

| Comparação | ΔFOPT (Sm³) | ΔFOPT % | ΔQ solicitado (Sm³/d) | ΔFWIT observado (Sm³) |
|---|---:|---:|---:|---:|
| PWL do MILP menos base OPM, **apenas diferença previsão−observação no mesmo vetor** | +455,112619 | +0,09049% | 0 | não aplicável à previsão |
| PWL do MILP menos melhor exploratório OPM, **grandezas/modelos e políticas diferentes** | −7.372,949881 | −1,44343% | 0 | não aplicável à previsão |
| OPM do vetor MILP (=base) menos melhor exploratório OPM, **comparação física descritiva entre políticas diferentes** | −7.828,0625 | −1,53252% | 0 | +61.631,25 |
| OPM do vetor MILP (=base) menos C038 OPM, **mesma família de controles fixos** | +6,78125 | +0,00135% | 0 | +454,50 |

As duas primeiras linhas reproduzem formalmente os deltas solicitados com `FOPT_MILP=FOPT_previsto`, mas **não medem ganho físico**. Na terceira linha, o resultado físico do vetor MILP perde em óleo e usa mais água que a exploração ampla; esta comparação identifica uma oportunidade fora do espaço modelado, não subotimalidade do solver dentro dele. A diferença para C038 é de apenas 6,78125 Sm³, menor que os erros típicos de validação da PWL e insuficiente para proclamar superioridade física robusta. A base histórica foi executada antes da campanha controlada; não há execução nova da solução MILP após o congelamento, mas existe execução do **mesmo vetor de setpoints e horizonte de 3600 dias** documentada em `egg-baseline` e `s00_base`. A equivalência completa de versões do deck não foi verificada nesta auditoria.

Indicador simples pedido `FOPT/Qinj_total_solicitado` (unidade dimensional: dias): base OPM 790,8265; MILP previsto 791,5420; melhor histórico OPM 803,1347. Como os três solicitam 636, essa razão só reescala FOPT e **não captura o derating**. Como diagnóstico adicional, `FOPT/FWIT_final` observado é 0,221321 para base e 0,231031 para o melhor histórico; não é KPI físico definitivo nem substitui modelagem temporal/econômica de água.

## 6. Versão antiga do MILP e limites da inferência

`03_Modelo_Reduzido/resultado_milp_reduzido.json` registra uma PWL anterior, com ótimo q=(59,5;93,75;73,625;91,125) e FOPT previsto 503.098,264 Sm³. Esse vetor **foi executado** no OPM, com FOPT 502.896,71875 e FWIT 2.264.674,75 Sm³, conforme `OPM_NOVAS_SIMULACOES/EXECUCAO_UBUNTU_MILP_CANDIDATA_001/resumo_resultados.txt`: −68,90625 Sm³ de óleo e −7.883,25 Sm³ de água frente à base histórica. É um trade-off local de menor água, mas não é o ótimo da referência congelada das 16 sessões. Seus outputs não devem ser usados como validação da nova PWL sem recalcular a predição da versão correta.

A PWL atual teve RMSE LOO **165,51 Sm³** em 40 casos permitidos e RMSE **193,48 Sm³** nos oito reservados, conforme [ANALISE_ETAPA2.md](../../03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/ANALISE_ETAPA2.md) e [VALIDACAO_TESTE_RESERVADO.md](../../03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/VALIDACAO_TESTE_RESERVADO.md). A diferença prevista entre alternativas perto do topo é pequena nessa escala; o erro de 455,113 Sm³ na base histórica é maior que ambos esses RMSEs. O vetor de oito controles em 79,5 não faz parte dos 40 casos usados no ajuste da PWL vigente; esta é uma verificação externa preexistente, embora histórica e não planejada como teste cego do modelo congelado. A coincidência do vetor com a base permite dizer que a decisão já foi simulada, não que a superfície nem o ótimo físico global foram certificados. A exploração ampla indica que a **escolha de manter quatro poços fixos** é uma restrição substantiva da pergunta científica. Alterá-la exigiria outra formulação e outra validação, que não foram feitas aqui.
