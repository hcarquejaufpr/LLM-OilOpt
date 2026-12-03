# Desenho físico do Benchmark P2 — artigo

**Status:** proposta de congelamento pré-OPM. Nenhuma simulação nova autorizada por este documento.

## 1. Objetivo

Construir dois surrogates fisicamente auditáveis para o P2:

- `FOPT_hat(q2,q3,q4,q5,q6,q7,q8)`
- `FWIT_hat(q2,q3,q4,q5,q6,q7,q8)`

com INJECT1 inicialmente fixo em 79,5 Sm³/d.

A prioridade é obter um modelo suficientemente identificável e simples para MILP/SOS2, sem transformar o aumento de complexidade do artigo em sobreajuste do surrogate.

## 2. Reuso legítimo dos dados existentes

Os **40 casos de calibração já aceitos** da campanha controlada atual podem continuar descrevendo os efeitos de:

- INJECT3;
- INJECT6;
- INJECT7;
- INJECT8;

quando INJECT2/4/5 permanecem em 79,5.

Eles não identificam os efeitos próprios de INJECT2/4/5.

Os oito C037–C044 já foram abertos na validação do P1 e, portanto, **não podem virar novo teste cego do P2**. Podem ser apenas diagnóstico secundário.

Os 36 históricos de transferência INJECT2/4/5 → INJECT3/6/7/8 também já foram examinados para motivar P2. Eles são úteis como diagnóstico de generalização/interação, mas **não devem ser rotulados retrospectivamente como teste reservado cego**.

## 3. Nova identificação de INJECT2/4/5

### Fase P2-E1 — 12 casos OFAT

Manter:
- INJECT1 = 79,5;
- os seis outros controles não testados = 79,5.

Variar individualmente INJECT2, INJECT4 ou INJECT5 nos níveis:

- 69,5;
- 59,5;
- 49,5;
- 34,5 Sm³/d.

Total: **12 novas simulações**.

O caso 79,5 já existe como baseline e não deve ser repetido apenas para preencher matriz.

### Papel dos 12 casos

Eles devem permitir:
- estimar a contribuição própria de q2/q4/q5 para FOPT;
- estimar a contribuição própria para FWIT;
- verificar monotonicidade local;
- verificar curvatura;
- medir WBHP/derating associados;
- decidir se cada novo controle pode ser representado linearmente ou requer PWL.

## 4. Família inicial do surrogate

Para evitar aumento artificial de complexidade física:

### Controles antigos q3/q6/q7/q8
Manter como **candidata inicial** a PWL com hinge 79,5, porque já possui evidência de calibração/LOO no P1.

### Novos controles q2/q4/q5
Não fixar knot antes dos 12 OFAT.

Comparar apenas famílias simples:
1. linear;
2. quadrática aditiva;
3. PWL com **um único knot pré-especificado a partir da matriz**, se houver suporte técnico antes do teste reservado.

A escolha será feita por calibração/validação cruzada, não pelo desempenho no conjunto reservado.

## 5. Modelo conjunto candidato

A primeira hipótese estrutural para P2 será um surrogate **aditivo de 7 variáveis**:

[
\widehat{y}(q)=\beta_0+\sum_{i\in\{2,3,4,5,6,7,8\}} f_i(q_i)
]

para `y = FOPT` e separadamente para `y = FWIT`.

Essa hipótese é deliberadamente simples.

Ela permite combinar:
- a informação controlada existente dos quatro controles antigos;
- a nova informação OFAT dos três controles novos.

Ela **não presume** que interações sejam ausentes fisicamente; apenas estabelece uma referência testável.

## 6. Teste real de interação/generalização

Para não concluir validade apenas com OFAT, criar uma fase separada antes do A×B.

### Fase P2-E2 — casos conjuntos reservados

Proposta mínima: **8 novos casos** que variem simultaneamente:
- pelo menos um de INJECT2/4/5;
- pelo menos dois de INJECT3/6/7/8;
- mantendo Qtotal ≤636;
- cobrindo regiões de água total distintas;
- evitando repetir os 36 históricos já examinados.

Esses 8 casos devem ser definidos e congelados **antes da execução da Fase E1 ser analisada em detalhe**, se quisermos tratá-los como teste reservado forte.

Os 8 não serão usados para:
- escolher família;
- escolher knot;
- recalibrar coeficientes.

Servirão para avaliar:
- erro FOPT;
- erro FWIT;
- ordenação de políticas;
- estabilidade em combinações conjuntas;
- evidência de interação não capturada.

## 7. Critério para aceitar o surrogate aditivo

Não definir um único percentual arbitrário agora.

Antes da execução, registrar critérios baseados em:
- RMSE/MAE absolutos;
- erro relativo versus amplitude das diferenças entre políticas;
- estabilidade de coeficientes em validação cruzada;
- capacidade de ordenar corretamente políticas relevantes;
- ausência de extrapolação fora da matriz.

A aceitação deverá considerar **FOPT e FWIT simultaneamente**.

Se o surrogate aditivo falhar no reservado:
- não adaptar o teste;
- registrar falha;
- promover uma nova etapa de modelagem com interações como problema separado.

## 8. Papel dos 36 históricos já disponíveis

Os 36 casos de transferência permanecem valiosos como **validação diagnóstica externa**.

Eles podem responder:
- o surrogate prevê corretamente o sinal do ganho?
- reproduz a ordem de magnitude dos ganhos de 10/20/30?
- captura a redução de FWIT?

Mas não são independentes de todas as decisões do P2, porque já foram consultados. Portanto, não substituem P2-E2.

## 9. Quantidade total nova proposta

- P2-E1: 12 OFAT;
- P2-E2: 8 reservados conjuntos.

Total máximo proposto nesta fase: **20 novas simulações OPM**.

Executar em duas tranches:
1. 12 E1;
2. revisar integridade e somente então decidir sobre os 8 E2, preservando seu congelamento.

Isso mantém o custo muito menor que uma campanha combinatória de 7 variáveis.

## 10. Ground truth antes do A×B

Antes da primeira sessão LLM P2:

1. congelar os dados usados;
2. congelar família e coeficientes de FOPT;
3. congelar família e coeficientes de FWIT;
4. congelar domínio;
5. congelar níveis de Wmax;
6. formular P2 independentemente da LLM;
7. resolver todas as instâncias Wmax;
8. criar testes privados e invariantes;
9. registrar solução de referência;
10. somente então preparar A e B.

## 11. Critério de não trivialidade

P2 só avança para A×B se o ground truth mostrar que:

- pelo menos uma solução ótima difere do baseline;
- pelo menos dois níveis de Wmax produzem políticas distintas **ou** trade-offs distintos relevantes;
- as soluções não são determinadas apenas por todos os controles em um único limite;
- o surrogate é suficientemente confiável no conjunto reservado.

Se P2 falhar nesse critério, o problema físico deve ser revisto **antes** das sessões LLM. Não se deve usar a campanha A×B para descobrir que o benchmark continua trivial.

## 12. Sequência proposta

1. Aprovar domínio preliminar de q2/q4/q5.
2. Congelar os 8 casos P2-E2.
3. Congelar os 12 casos P2-E1.
4. Executar E1.
5. Calibrar FOPT/FWIT sem abrir E2.
6. Abrir E2 e avaliar.
7. Decidir se o surrogate aditivo é suficiente.
8. Construir/validar o MILP P2.
9. Confirmar não trivialidade.
10. Congelar campanha A×B P2.
