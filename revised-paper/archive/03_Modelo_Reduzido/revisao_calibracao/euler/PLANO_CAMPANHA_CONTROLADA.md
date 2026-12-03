# Campanha controlada — somente proposta

Euler, 2026-10-19. **Nenhum OPM foi executado, nenhum deck criado, nenhum modelo alterado.** A direção de campanha controlada por etapas foi definida por HC: 48 casos planejados e Etapa 1 limitada a 13 casos, com revisão obrigatória antes de expansão. Os números não são garantia estatística nem limiar de aceitação. Somente os arquivos desta pasta foram gravados.

## Problema preservado

Fixar INJECT1/2/4/5 em 79,5 m³/d em todas as simulações futuras; variar apenas q3/q6/q7/q8. Preservar q_i≥59,5, limites superiores históricos por poço e soma dos livres≤318 m³/d (capacidade de campo≤636). T=3600 dias, mesmo deck/realização/controles e mesma versão de Flow congelados. WBHP permanece validação externa; solicitar vazão não assegura realizá-la, sobretudo em INJECT6/8. Extrair séries, não só valores finais.

Com outros três livres≥59,5, a capacidade implica q3 e q7≤139,5 mesmo que limites marginais históricos sejam 140,25 e 147. Não criar cenários que combinem máximos incompatíveis. A alternativa diagnóstica de37 casos cobre região limitada; a recomendação final de48 inclui os11 vértices e seu treino tem fecho convexo igual ao politopo aprovado. Cobertura geométrica não garante precisão no interior nem fidelidade física uniforme. Não reduzir formalmente nem ampliar domínio do modelo atual por causa destes pontos.

## Proposta exata em estágios

| Opção | Novos casos | Papel / justificativa | Limitação |
|---|---:|---|---|
| Ensaio inicial | 13 | Centro (70,70,70,70) + 3 níveis em cada eixo (59,5;79,5;100), demais livres=70 | Identifica 9 coeficientes hinge aditivos; não identifica interações |
| Mínimo aditivo verificável | 25 =13+8+4 | 13 treino, 8 teste reservado, 4 validação física adaptativa | Só diagnóstico preliminar de interações; teste pequeno |
| Diagnóstico local staged | 37 =13+12+8+4 | Acrescenta 12 pontos em pares antes de abrir teste; 25 treino, 8 teste, 4 validação | Ainda região local/intermediária; não suficiência universal |
| Recomendação domínio aprovado | 48 =13+12+11+8+4 | 36 treino com todos11 vértices, 8 teste e4 validação futura | Cobertura geométrica não é garantia física uniforme |

Estágio 1: 13 casos de treino. Gate técnico: convergência, final em 3600 dias, origem/unidades, vazão solicitada×realizada, pressão e posto da matriz. Antes do Flow, confirmar o modelo-alvo: a matriz tem posto pleno apenas para knots novos pré-especificados em 79,5, não para os hinges históricos. Não usar teste reservado para decidir ou ajustar nessa fase.

Estágio 2: 12 casos adicionais de treino: cada um dos seis pares recebe (59,5;59,5) e (79,5;79,5), demais livres=70. A escolha permite identificar efeitos cruzados sem ultrapassar capacidade. Examinar resíduos de treino e validação cruzada interna; especificar antecipadamente candidatos e estratégia de escolha. Melhor ajuste no treino não justifica sozinho incluir interações. Testar total variável é parte do desenho: treino axial/pares tem soma livre de259 a310 e pares259 e299; teste inclui duas alocações em318. Não adicionar `Qtotal` linear simultaneamente às quatro vazões e intercepto: como os fixos são constantes, seria combinação linear exata e causaria deficiência de posto.

Estágio 2b para manter o domínio aprovado: acrescentar os11 vértices enumerados do politopo (caixa histórica∩soma≤318) ao treino, antes de abrir os testes. São11 pontos novos distintos dos25 iniciais. O fecho convexo dos36 pontos de treino passa a cobrir todo o politopo de setpoints aprovado por construção, pois inclui todos os seus vértices. Isso é cobertura geométrica, não prova de erro pequeno em todo interior nem validação física universal.

Estágio 3: abrir oito testes somente após congelar coeficientes, knots e seleção do modelo. Os oito pontos já constam no CSV e devem ficar ocultos da LLM e da seleção do ajuste. Este arquivo acessível aos pesquisadores não é cegamento contra acesso indevido: manifesto e controles de exposição são necessários. São oito verificações descritivas, não tamanho amostral universalmente suficiente.

Estágio 4: quatro novas validações físicas depois do ajuste, sem usar ótimo/P1/P2/P3 já expostos: (V1) candidato ótimo novo do modelo, (V2) candidato com redução de total, (V3) candidato com maior risco de pressão entre soluções factíveis e (V4) perturbação local inédita do novo candidato. A seleção deve ser algoritmicamente definida antes de abrir resultados desses quatro casos. São quatro slots, não quatro setpoints já calculados: se coincidir com controle já observado, escolher próximo ponto distinto com regra predefinida ou registrar replay como controle, sem contá-lo como validação inédita. Não prometer quatro pontos independentes de seleção: validação física adaptativa mede desempenho do procedimento de escolha. Seus dados nunca retroalimentam ajuste sem nova versão e novo teste.

`setpoints_propostos.csv` contém44 setpoints fixados (36 treino incluindo11 vértices+8 teste); V1–V4 estão deliberadamente sem números porque dependem de modelo futuro. Há44 controles distintos, todos factíveis. O ótimo antigo e P1/P2/P3 não foram usados como amostras novas nem como teste reservado. Comparar CSV contra manifesto completo de controles históricos antes de agendar: um ponto coincidente é replay, não amostra física inédita.

## Posto: o que foi calculado e o que não significa

`gerar_plano.py` executa somente álgebra e escreve CSV/JSON locais. Candidato de nove colunas: intercepto, quatro q escalados como (q−70)/10 e quatro hinges max(0,(q−79,5)/10). Knots=79,5 são proposta de projeto explícita, não mediana calculada com teste nem decisão de trocar o modelo atual.

- Treze pontos: posto 9/9, condição escalada≈6,24; para 15 colunas (mais seis produtos cruzados) posto9/15.
- Vinte e cinco pontos: posto9/9, condição≈4,69; com seis interações posto15/15, condição≈6,36.

Posto pleno remove não identificabilidade linear nesse candidato e nesses pontos; não prova ausência de viés, precisão, concavidade, fidelidade física, adequação de knots ou quantidade suficiente de dados. Modelo de 15 coeficientes deixa somente dez graus de liberdade residuais nos25 pontos; com36 pontos são21 graus de liberdade, sem garantia estatística adicional automática. Condicionamento depende da escala e parametrização. Se knots forem movidos, recalcular posto antes de aceitar desenho. Total variável evita confinamento ao hiperplano de soma constante, mas não elimina acoplamentos físicos.

## Custo ancorado em logs reais já existentes

Fontes lidas (nenhum comando Flow):
- `OPM_NOVAS_SIMULACOES/ROBUSTEZ_LOCAL_MILP_001/p1_q3_up_q7_down/logs/flow.stdout`: Simulation time78,53s.
- `.../p2_q6_down_q8_up/logs/flow.stdout`:89,56s.
- `.../p3_q6_up_q8_down/logs/flow.stdout`:105,39s; setup0,74s; 1 MPI×2 OMP.
- `OPM_NOVAS_SIMULACOES/EXECUCAO_UBUNTU_MILP_CANDIDATA_001/logs/flow.stdout`:64,74s.
- `.../auditoria/pre_execucao_protegida_20261018T222511-0300/logs/flow.stdout`:164,44s (execução preservada; variação real, não repetir como nova amostra).

Faixa observada de simulation time:64,74–164,44s/caso. Não é distribuição preditiva nem tempo ponta a ponta; setup, staging, extração, checagem, I/O e falhas acrescentam custo. Novos controles podem exigir passos menores e superar faixa.

| Quantidade | Sequencial: soma dos tempos usando faixa observada | Dois jobs simultâneos: piso ideal sem contenção |
|---|---|---|
| 13 | 14,0–35,6min | 7,6–19,2min (7 lotes) |
| 25 | 27,0–68,5min | 14,0–35,6min (13 lotes) |
| 37 | 39,9–101,4min | 20,5–52,1min (19 lotes) |
| 48 (recomendação completa) | 51,8–131,6min | 25,9–65,8min (24 lotes) |

Paralelismo não foi medido e exige ao menos quatro threads disponíveis para reproduzir dois jobs de2 OMP, memória e disco suficientes e isolamento dos diretórios. Tempos ideais não garantem speedup; contenção pode piorar. Recomendação de baixo consumo: sequencial, um caso de cada vez, com gates entre estágios. Reservar janela operacional de3–4h para48 casos é margem administrativa proposta, não estimativa validada; trabalho de análise/QA vem separado e não tem duração mensurada. Não disparar a campanha com base nesta estimativa sem a decisão correspondente.

## Impacto e riscos

Aditivo hinge preserva interpretabilidade e PWL separável; sinais de coeficientes pós-ajuste devem ser auditados, sem forçar concavidade sem decisão. Se côncavo, referência LP pode ser equivalente ao MILP de adjacência; recorte MILP/SOS2 permanece e necessita nova auditoria com coeficientes novos.

Interações q_iq_j tornam função bilinear: não podem ser inseridas silenciosamente no MILP linear/SOS2 univariado. Servem primeiro como diagnóstico de inadequação do aditivo. Incorporá-las exigiria desenho/linearização multivariada, limites e validação adicionais, potencialmente mais binárias e mais amostras; isso exige decisão HC. Não prometer que37 ou48 casos sustentam esse modelo final.

Vantagem: elimina variação dos quatro poços omitidos que confundia121/122 casos históricos; permite observar efeito de total abaixo da capacidade e separar treino de teste desde a seleção de features. Riscos: amostragem física finita, sem garantia uniforme de precisão apesar do fecho convexo completo; pressão limitada, controles efetivos não iguais aos solicitados, mudanças de regime, limiares ainda não definidos e seleção adaptativa. Não publicar benefício A/B antes de congelar nova referência e reavaliar PWL/MILP.

Recomendação única para manter o domínio aprovado: planejar48 slots (13 eixos+12 pares+11 vértices de treino+8 teste+4 validação física adaptativa), autorizar por estágios começando13; não consumir oito testes nem quatro validações até decisão de continuar. Se evidência de acoplamento ou pressão invalidar aditivo, interromper expansão automática, registrar e devolver decisão científica. Esta entrega é planejamento completo possível sem Flow; não dá autorização de executar.

## Revisão cruzada Wegener

**[REFINAMENTO TÉCNICO DO PLANEJAMENTO]** A crítica de Wegener aos pares84/64 foi incorporada sem aumentar custo: cada par agora usa os dois cantos conjuntos (59,5;59,5) e (79,5;79,5), demais livres70. Centro e variações de um eixo nesses mesmos níveis já existem. Portanto, cada par possui dois retângulos fechados: centro, variação individual i, variação individual j e canto conjunto. A diferença mista `F(a,a)−F(a,70)−F(70,a)+F(70,70)` cancela exatamente qualquer resposta aditiva separável, inclusive curvatura univariada não capturada pelo hinge. Para um modelo bilinear, dividir por `(a−70)^2` recupera o coeficiente cruzado. Isso fornece diagnóstico de não aditividade nas duas regiões amostradas, sem demonstrar que toda interação é bilinear ou que não há efeitos de ordem superior. Tolerâncias devem considerar erro numérico do simulador e mudança de regime físico. Quantidades37/48 não derivam de fonte bibliográfica.


**[ATUALIZAÇÃO DE COBERTURA]** A alternativa37 fica apenas como diagnóstico local: não sustenta manter a caixa/politopo original como domínio final validado. A recomendação48 inclui todos11 vértices em treino; posto hinge9/9 e interações15/15, números de condição escalados8,42 e14,16. Oito testes continuam pequenos e predominantemente interiores, embora dois estejam na face de capacidade. Antes de qualquer alegação de validade uniforme em toda a fronteira, planejar testes reservados adicionais de faces/arestas conforme erros e decisões HC, sem consumir teste atual para reajuste. Não há garantia de suficiência universal por incluir vértices.

Verificação final da geometria:44 vetores distintos,36 treino e8 teste sem coincidências entre partições;11 vértices distintos preservados. Inclusão de todos vértices mantém fecho convexo do treino igual ao politopo aprovado. Cada um dos12 cantos conjuntos possui os três pontos complementares no treino. Recalcular matriz quando mudar knots, níveis ou domínio.

**[PARECER FINAL Wegener]** Revisão técnica concorda com plano48 como investigação auditável, sem suficiência garantida. Os contrastes valem nos níveis escolhidos e com demais livres70; WBHP e controle realizado podem produzir não aditividade composta. O fecho convexo completo não elimina erro no interior nem substitui validação física.
