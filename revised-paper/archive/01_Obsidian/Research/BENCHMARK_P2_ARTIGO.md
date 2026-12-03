# Benchmark P2 do artigo — otimização decisória óleo × água

**Status:** proposta científica em preparação. Não executar LLM nem OPM até congelamento explícito do protocolo.

## 1. Motivação

O benchmark P1 confirmou que A e B conseguem formular corretamente o mesmo MILP-PWL, mas o ótimo matemático coincidiu com o caso-base já existente:

- q3=q6=q7=q8=79,5 Sm³/d;
- FOPT OPM do vetor = 502.965,625 Sm³;
- FOPT previsto pela PWL = 503.420,738 Sm³.

Assim, P1 avaliou principalmente **correção de formulação, executabilidade e rastreabilidade**. Ele não demonstrou uma nova política operacional encontrada pelo MILP.

O P2 deve exigir uma decisão não trivial e fisicamente verificável.

## 2. Pergunta do P2

> Dada uma capacidade total de injeção de água e limites individuais dos poços, como redistribuir a injeção entre sete injetores para maximizar a produção acumulada de óleo, respeitando um limite explícito de água injetada acumulada?

O objetivo é produzir uma política que **não seja conhecida a priori** e que possa ser validada fisicamente no OPM Flow.

## 3. Variáveis de decisão

Manter INJECT1 fixo em 79,5 Sm³/d inicialmente.

Liberar:

- INJECT2;
- INJECT3;
- INJECT4;
- INJECT5;
- INJECT6;
- INJECT7;
- INJECT8.

Total: **7 variáveis contínuas de controle**.

A ampliação é sustentada pela exploração histórica: os melhores cenários reduzem sistematicamente INJECT2/4/5 e redistribuem capacidade para outros injetores.

## 4. Respostas físicas a modelar

Construir dois modelos reduzidos independentes, calibrados sobre a mesma campanha controlada:

1. `FOPT_hat(q)` — óleo acumulado previsto;
2. `FWIT_hat(q)` — água injetada acumulada prevista.

Cada surrogate deve ter:
- domínio explicitado;
- métrica de ajuste;
- validação cruzada;
- teste reservado;
- erro absoluto reportado;
- decisão de família tomada **antes** do teste reservado.

A PWL atual de quatro variáveis não será reaproveitada como modelo físico do P2.

## 5. Formulação principal — ε-constraint

Para um orçamento de água `Wmax`:

[
\max_q \widehat{FOPT}(q)
]

sujeito a:

[
\widehat{FWIT}(q) \le W_{max}
]

[
\sum_{i=1}^{8} q_i \le 636
]

[
q_i^{min} \le q_i \le q_i^{max}
]

com INJECT1 fixo e sete decisões.

A formulação PWL/SOS2 deve ser explícita e MILP-compatível.

## 6. Fronteira óleo–água

Não usar um único valor de Wmax escolhido após ver resultados.

Antes das execuções LLM, congelar uma pequena grade de orçamentos de água baseada no caso-base físico:

[
FWIT_{base}=2.272.558\;Sm^3
]

Proposta inicial de níveis relativos:

- 100% da água-base;
- 99%;
- 98%;
- 97%.

Esses valores são **provisórios** até verificar se estão dentro do domínio calibrado do novo surrogate.

Para cada Wmax, obter:
- política MILP;
- FOPT previsto;
- FWIT previsto;
- gap;
- solução OPM posterior;
- erro previsão × OPM;
- ganho de óleo versus base;
- redução de água versus base.

O resultado científico será uma pequena **fronteira empírica óleo–água**, não apenas um único ótimo.

## 7. Por que P2 é mais complexo que P1

P1:
- 4 decisões;
- 1 resposta principal;
- capacidade total;
- solução no hinge central;
- nenhum trade-off explícito.

P2:
- 7 decisões;
- 2 respostas físicas;
- capacidade total;
- restrição adicional de FWIT;
- múltiplos níveis de Wmax;
- SOS2/PWL para mais variáveis e respostas;
- necessidade de coerência entre FOPT e FWIT;
- solução não conhecida previamente;
- validação física da política resultante.

Isso cria complexidade estrutural e decisória, não apenas sintática.

## 8. Critério de sucesso físico

P2 só deve ser chamado de otimização operacionalmente útil se ao menos uma política validada no OPM:

1. for admissível sob o problema congelado;
2. diferir do caso-base;
3. produzir trade-off quantificável;
4. apresentar erro surrogate dentro dos limites definidos previamente;
5. não depender de extrapolação não validada.

Não é necessário que toda política domine o caso-base em óleo e água simultaneamente; o objetivo da ε-constraint é caracterizar trade-offs.

## 9. Relação com o experimento A × B

P1 permanece como **Nível 1**.

P2 será **Nível 2**, usado para testar H3:

> O benefício de SDD/TDD aumenta quando a formulação envolve mais decisões, múltiplas respostas físicas e restrições acopladas?

A e B devem receber exatamente o mesmo problema P2, dados, solver e critérios externos.

A diferença entre as condições continua sendo:
- A: linguagem natural;
- B: SDD + LLM + TDD.

## 10. Métricas A × B do P2

Além das métricas do P1:

### Correção estrutural
- variáveis corretas;
- limites corretos;
- capacidade correta;
- PWL/SOS2 correto para FOPT;
- PWL/SOS2 correto para FWIT;
- restrição ε correta;
- unidade correta de FWIT;
- mesma política compartilhada entre os dois surrogates;
- tratamento correto dos poços fixos/livres.

### Correção numérica
- objetivo correto;
- solução factível;
- gap;
- invariantes;
- políticas para todos os Wmax;
- monotonicidade esperada da fronteira quando aplicável.

### Processo
- primeira formulação válida;
- tempo total;
- tokens;
- comandos/eventos;
- correções necessárias;
- rastreabilidade requisitos→equações→código→testes.

### Validação física
- FOPT previsto × OPM;
- FWIT previsto × OPM;
- decisão MILP × política aplicada;
- ganho/trade-off físico.

## 11. Tamanho confirmatório

Não fixar tamanho com objetivo de obter p<0,05.

Antes de qualquer saída P2, congelar o número de pares. Uma campanha de **12 pares** é uma candidata razoável por:
- maior resolução que n=8;
- seis pares por ordem AB/BA;
- custo ainda controlável.

A decisão final sobre n deve ser registrada antes do primeiro run e não alterada com base nos resultados.

## 12. Etapas antes do A × B

1. Definir domínio físico de INJECT2/4/5.
2. Executar campanha física mínima de identificação.
3. Calibrar FOPT e FWIT.
4. Reservar casos de teste.
5. Escolher e congelar os dois surrogates.
6. Construir ground truth P2 independente da LLM.
7. Resolver P2 de referência.
8. Validar pelo menos as políticas-chave no OPM.
9. Somente então congelar prompts A/B, SDD, TDD, rubrica e tamanho amostral.
10. Executar campanha confirmatória P2.

## 13. Separação metodológica

O P2 não substitui nem reinterpreta retrospectivamente o P1.

P1 responde:
> A e B conseguem formular o benchmark nominal simples?

P2 responde:
> Quando a formulação é mais complexa e realmente decisória, o contraste A×B muda?

Essa separação deve permanecer explícita no artigo.

## 14. Decisão de escopo: MILP no artigo, MIQP como horizonte

Os resultados de seleção pré-E2 alteraram a interpretação metodológica do P2, mas **não mudam o benchmark principal do artigo**.

Com 52 casos de calibração, tanto FOPT quanto FWIT selecionaram a família `quadratico_7d` como melhor surrogate físico segundo o protocolo pré-definido:

- FOPT: RMSE LOO = 182,067 Sm³; MAE LOO = 133,763 Sm³; 52/52 folds válidos;
- FWIT: RMSE LOO = 1.994,346 Sm³; MAE LOO = 1.303,575 Sm³; 52/52 folds válidos.

Isso cria uma distinção importante:

- **surrogate físico preferido pelos dados:** quadrático aditivo;
- **classe principal do benchmark do artigo:** MILP-PWL/SOS2.

A decisão é manter o artigo focado em MILP-PWL/SOS2, preservando a pergunta experimental originalmente proposta e evitando introduzir uma segunda classe de otimização no mesmo benchmark A×B.

O surrogate quadrático será representado no MILP por discretização PWL/SOS2 determinística, conforme `03_Modelo_Reduzido/P2_ARTIGO_20261022/P2_REPRESENTACAO_MILP_PWL.md`.

O artigo deverá registrar explicitamente que a identificação empírica favoreceu uma forma quadrática e que isso aponta para uma extensão natural em **MIQP**, na qual os termos quadráticos poderiam ser utilizados diretamente, sem a aproximação PWL.

### Horizonte indicado pelo artigo

A extensão MIQP não será usada para reinterpretar o benchmark atual nem para alterar o protocolo após observar resultados.

Ela será apresentada como **trabalho futuro motivado empiricamente**, com a seguinte questão:

> Em problemas nos quais a identificação física favorece surrogates quadráticos, a adoção direta de MIQP pode preservar maior fidelidade do modelo e reduzir a necessidade de discretização PWL, mantendo qualidade e viabilidade computacional compatíveis com aplicações de otimização operacional?

Essa extensão será desenvolvida na dissertação como parte de uma arquitetura mais ampla de seleção de formulações.

### Implicação para a narrativa científica

A sequência do artigo passa a ser explicitamente:

**OPM → identificação do surrogate → surrogate quadrático selecionado → representação PWL/SOS2 → MILP → validação física**

e o horizonte futuro:

**OPM → identificação do surrogate → surrogate quadrático → MIQP → comparação com MILP-PWL**

O fato de o melhor surrogate ter sido quadrático não constitui falha do MILP; constitui evidência de que **a classe da formulação e a forma física do surrogate são decisões distintas**.

