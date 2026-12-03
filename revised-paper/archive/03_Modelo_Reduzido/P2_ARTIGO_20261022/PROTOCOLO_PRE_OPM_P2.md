# Protocolo pré-OPM do Benchmark P2

Data de congelamento lógico da matriz: 22/10/2026.

**Status:** matriz definida e versionada. Este documento **não autoriza execução OPM**.

## Objetivo

Preparar a campanha física mínima para o Benchmark P2 do artigo, preservando separação entre calibração e teste reservado.

Arquivo de matriz: `MATRIZ_P2_E1_E2.csv`.

## P2-E1 — calibração adicional

São **12 casos OFAT**:

- INJECT1 permanece 79,5 Sm³/d;
- baseline dos demais poços = 79,5 Sm³/d;
- apenas um entre INJECT2/4/5 é reduzido por vez;
- níveis: 69,5; 59,5; 49,5; 34,5 Sm³/d.

Esses casos entram na calibração juntamente com os 40 casos controlados já permitidos do P1.

Total previsto de calibração P2: **52 casos**.

## Identificabilidade antes da execução

Usando apenas a matriz de setpoints:

- modelo linear aditivo de 7 variáveis: **posto 8/8**;
- quadrático aditivo de 7 variáveis: **posto 15/15**;
- PWL com hinge 79,5 em todos os 7 controles: **posto 12/15**, inadequada porque os novos controles q2/q4/q5 só são amostrados abaixo de 79,5;
- modelo híbrido com q2/q4/q5 lineares e PWL79 para q3/q6/q7/q8: **posto 12/12**;
- modelo híbrido com q2/q4/q5 quadráticos e PWL79 para q3/q6/q7/q8: **posto 15/15**.

Portanto, o desenho suporta uma família híbrida identificável sem inventar hinges não amostrados para q2/q4/q5.

## P2-E2 — teste reservado

São **8 casos conjuntos novos**, definidos antes de qualquer resultado P2-E1.

Regras atendidas:
- todos mantêm INJECT1=79,5;
- todos variam pelo menos um entre INJECT2/4/5;
- todos variam simultaneamente pelo menos dois controles entre INJECT3/6/7/8;
- todos respeitam Qtotal≤636;
- todos respeitam os limites atuais de q3/q6/q7/q8;
- q2/q4/q5 permanecem dentro do domínio preliminar [34,5;79,5];
- nenhum dos oito vetores coincide com qualquer um dos 717 registros de fonte já reconstruídos.

Distribuição de carga:
- P2R01–P2R03: Qtotal=606 Sm³/d;
- P2R04–P2R08: Qtotal=636 Sm³/d.

Os oito casos são **reservados**. Não usar seus resultados para:
- escolher família;
- escolher knot;
- escolher coeficientes;
- redesenhar E1;
- alterar critérios de aceitação.

## Famílias candidatas antes do reservado

Para FOPT e FWIT, avaliar separadamente:

1. linear aditivo 7D;
2. quadrático aditivo 7D;
3. híbrido: q2/q4/q5 lineares + PWL79 para q3/q6/q7/q8;
4. híbrido: q2/q4/q5 quadráticos + PWL79 para q3/q6/q7/q8.

A escolha deve usar apenas os 52 casos de calibração e validação cruzada.

Não criar knot novo com base no desempenho dos oito reservados.

## Critérios a congelar antes da execução

Ainda precisam ser formalizados numericamente antes de rodar OPM:

- regra de seleção entre famílias;
- métricas mínimas para FOPT;
- métricas mínimas para FWIT;
- estabilidade dos coeficientes;
- tratamento de ordenação de políticas;
- política para folds com perda de posto;
- critério de extrapolação;
- regra de aceitação/rejeição do surrogate P2.

## Ordem operacional recomendada

1. revisar e aprovar a matriz;
2. congelar hashes;
3. executar apenas P2-E1;
4. calibrar FOPT e FWIT sem abrir P2-E2;
5. congelar família/coeficientes;
6. executar P2-E2;
7. avaliar sem reajuste;
8. somente se aceito, construir ground truth MILP P2;
9. confirmar que o problema é não trivial;
10. depois preparar A×B.

## Bloqueio

Nenhuma chamada LLM P2 e nenhuma simulação OPM P2 deve ocorrer apenas por existência deste protocolo. É necessária autorização explícita de Henrique para a tranche física.
