# Comparador físico aprovado — família N0/N1

## Família e escopo

N1 conserva o problema matemático de N0 e reduz apenas a prescrição de construção do MILP. Por isso, o comparador físico do artigo utiliza as cinco políticas de referência originais P2 v3 (N0/N1). A extensão N2 altera o problema e não será misturada a esta comparação. PLANO_N2.json permanece alternativa não autorizada.

Serão executados pelo usuário quatro casos P1–P4, com reuso da simulação uniforme P5 existente. O horizonte, deck, controles de produção, limite físico de pressão e domínios dos injetores são preservados. Este é um benchmark físico complementar posterior, independente da comparação experimental cega A × B e sem refit do modelo reduzido.

## Definição matemática

Para cada política k, seja Q_k a soma das oito vazões **solicitadas** na solução de referência original. Seja q̄_k=Q_k/8. Define-se o vetor comparador pela solução única do problema estritamente convexo:

    minimizar   Σ(i=1,...,8) (q_i − q̄_k)²
    sujeito a   Σ(i=1,...,8) q_i = Q_k
                q_1 = 79,5 Sm³/d
                l_i ≤ q_i ≤ u_i  (i=2,...,8).

Como a soma é fixa, isso equivale a minimizar a dispersão (ou soma dos quadrados) das vazões. Não utiliza produção de óleo, resultados do simulador ou ajuste favorável ao otimizador na escolha das alocações. As condições de otimalidade dão:

    q_i = min(u_i, max(l_i, c_k)), i=2,...,8,
    79,5 + Σ(i=2,...,8) min(u_i, max(l_i, c_k)) = Q_k.

O vetor q é único; c_k pode não ser único quando todos os poços livres estão saturados. Isso não afeta a alocação. Os limites são 34,5–79,5 para INJECT2/4/5 e 59,5–140,25 para INJECT3, 59,5–118,35 para INJECT6, 59,5–147 para INJECT7 e 59,5–112,5 para INJECT8; INJECT1 é fixo. A capacidade total original é 636 Sm³/d. Os vetores aprovados constam de PLANO_N0.json e respeitam esses limites.

| Política | Q solicitado (Sm³/d) | INJECT2/4/5 | INJECT3/6/7/8 | Ação |
|---|---:|---:|---:|---|
| P1 | 421,592163945 | 34,697387982 | 59,5 | Simular |
| P2 | 485,484403599 | 55,994801200 | 59,5 | Simular |
| P3 | 549,628436081 | 67,161205154 | 67,161205154 | Simular |
| P4 | 617,587179939 | 76,869597134 | 76,869597134 | Simular |
| P5 | 636 | 79,5 | 79,5 | Reutilizar |

A igualdade dos oito injetores só é possível em Q=636, pois INJECT1 é fixo. A igualdade dos sete livres exige 496≤Q≤636 dentro da capacidade do benchmark. Em P1/P2, os quatro poços com mínimo 59,5 permanecem nesse mínimo, enquanto o restante é repartido igualmente entre os outros três. Chamar esses casos de **distribuição de mínima dispersão sob limites**, explicitando que não são oito vazões iguais.

## Comparação sem confundir alocação e quantidade de água

Registrar, para otimizado e comparador, Q solicitado, vetor q, FWIT acumulado, FWIT/T, soma das médias temporais WWIR por poço, FOPT, pressão máxima, horizonte e procedência. FWIT/T e médias das taxas podem diferir ligeiramente por discretização/precisão de saída; reportar ambas, sem forçar igualdade. Calcular diferenças otimizado menos comparador em FOPT e FWIT e razões FOPT/FWIT como descrição, sem interpretar a razão como estimativa causal.

O contraste é pareado por **mesmo total solicitado**, não por mesmo FWIT realizado. Se uma solução produzir mais óleo e injetar mais água, a comparação não isola o efeito de alocação: relatar explicitamente esse confundimento. Não atribuir o acréscimo exclusivamente à distribuição otimizada. Mais óleo com água realizada menor ou igual constitui vantagem conjunta observada entre essas duas alternativas, não prova de ótimo físico global ou efeito causal isolado da distribuição. Não aplicar correção linear do óleo pela água nem extrapolação não validada para fabricar igualdade.

Não se ajusta o comparador para satisfazer epsilon: isso mudaria o total solicitado pareado. A triagem do modelo reduzido já indica excedentes de FWIT sobre epsilon em P2–P4 para a distribuição de mínima dispersão. Esses casos não são soluções viáveis das mesmas políticas MILP sob o orçamento de água; são comparadores com a mesma solicitação operacional. Mostrar os excedentes físicos após OPM e manter essa distinção explícita. Igualar água realizada exigiria outro desenho e autorização; não está incluído.

## Execução e preservação

A aprovação permite preparar e disponibilizar a execução direta pelo usuário. O Codex não inicia Flow. AUTORIZACAO.json vincula exclusivamente a família N0 ao hash do plano aprovado; não libera N2, abertura de A/B ou alteração do manuscrito. Referências, scripts históricos e resultados são somente lidos. Novas saídas ficam em execucoes/N0/P*/. Interrupções e falhas permanecem registradas sem repetição automática de casos iniciados.
