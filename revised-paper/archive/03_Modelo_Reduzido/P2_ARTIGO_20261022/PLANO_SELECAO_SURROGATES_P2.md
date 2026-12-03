# Plano de seleção dos surrogates P2 — pré-OPM

Data: 22/10/2026.

**Status:** critérios metodológicos pré-definidos; não autoriza execução OPM.

## 1. Objetivo

Escolher separadamente um surrogate para:

- FOPT acumulado;
- FWIT acumulado;

usando somente os **52 casos de calibração** do P2 (40 existentes + 12 P2-E1), preservando os 8 P2-E2 como teste reservado.

## 2. Famílias candidatas congeladas

Avaliar exatamente estas quatro famílias para cada resposta:

1. linear aditivo 7D;
2. quadrático aditivo 7D;
3. híbrido L/PWL:
   - q2/q4/q5 lineares;
   - q3/q6/q7/q8 PWL com hinge 79,5;
4. híbrido Q/PWL:
   - q2/q4/q5 quadráticos aditivos;
   - q3/q6/q7/q8 PWL com hinge 79,5.

Não adicionar família após observar P2-E2.

## 3. Elegibilidade estrutural

Uma família só pode ser selecionada se:

- matriz de projeto tiver posto completo no ajuste total;
- todos ou quase todos os folds de validação cruzada forem estimáveis; qualquer falha deve ser explicitamente reportada;
- coeficientes e predições forem finitos;
- não houver extrapolação fora do domínio de treinamento ao resolver o P2;
- a representação puder ser convertida em MILP/SOS2 de forma inequívoca.

## 4. Regra de seleção na calibração

A seleção será feita **antes de abrir P2-E2**.

Ordem de decisão:

1. menor RMSE em validação cruzada leave-one-out (LOO);
2. se a diferença de RMSE LOO entre duas famílias for <5%, preferir a de menor número de parâmetros;
3. usar MAE LOO e erro máximo apenas como métricas secundárias de diagnóstico;
4. registrar estabilidade dos coeficientes entre folds;
5. não usar P2-E2 para desempatar.

A regra vale separadamente para FOPT e FWIT. As duas respostas não precisam selecionar a mesma família.

## 5. Estabilidade

Registrar:

- rank por fold;
- condição da matriz escalada;
- mudança relativa máxima da norma dos coeficientes não constantes entre folds;
- erro máximo LOO.

Instabilidade severa não será escondida por bom RMSE médio.

## 6. Avaliação reservada P2-E2

Após congelar família e coeficientes:

- executar os 8 casos P2-E2;
- calcular MAE, RMSE, erro máximo e erro relativo;
- comparar sinal e ordenação das políticas;
- avaliar FOPT e FWIT separadamente.

Nenhum coeficiente pode ser reajustado com P2-E2.

## 7. Critério de adequação para otimização

O surrogate não será aceito apenas porque o MAPE percentual é baixo em valores acumulados grandes.

Para avançar ao MILP P2, exigir simultaneamente:

1. erro reservado coerente com o erro de validação cruzada, sem degradação abrupta;
2. erros absolutos menores que a escala das diferenças de decisão que o P2 pretende distinguir;
3. ausência de inversões graves de ordenação entre políticas relevantes;
4. comportamento numericamente estável no domínio;
5. nenhuma solução ótima baseada em extrapolação.

O ponto 2 será avaliado comparando erro do surrogate com a amplitude entre políticas P2-E2 e, depois, com diferenças entre soluções candidatas do ground truth.

## 8. Regra de falha

Se FOPT ou FWIT não atenderem aos critérios:

- não executar A×B P2;
- não alterar o reservado;
- registrar a falha do surrogate;
- abrir uma nova fase de modelagem, explicitamente separada, possivelmente com interações e/ou novos casos físicos.

## 9. Critério de não trivialidade do ground truth

Mesmo com surrogates aceitos, o P2 só segue para A×B se a solução de referência demonstrar:

- pelo menos uma política ótima distinta da base;
- pelo menos dois níveis de Wmax com políticas diferentes ou trade-offs substantivamente distintos;
- nenhuma solução determinada trivialmente por um único limite óbvio;
- factibilidade e gap do solver documentados.

## 10. Validação OPM das políticas MILP

Antes do A×B, executar no OPM as políticas-chave produzidas pelo ground truth P2, no mínimo:

- ótimo com Wmax=100% da base;
- uma solução intermediária;
- a solução mais restritiva de água que permaneça dentro do domínio validado.

Essas execuções servem para verificar que o P2 realmente produz decisão física não trivial antes de usá-lo como benchmark de formulação por LLM.

## 11. Princípio metodológico

O desenho não será modificado para produzir diferença estatística A×B.

A sequência é:

**problema físico válido → surrogate validado → MILP não trivial → protocolo A×B congelado → experimento.**

