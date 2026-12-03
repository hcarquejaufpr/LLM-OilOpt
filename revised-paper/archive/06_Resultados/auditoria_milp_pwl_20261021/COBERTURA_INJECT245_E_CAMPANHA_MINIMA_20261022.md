# Cobertura histórica de INJECT2/4/5 e proposta de campanha mínima — 22/10/2026

## Objetivo

Avaliar, sem executar OPM, se os dados já existentes permitem ampliar o problema de 4 para 7 variáveis de decisão, liberando INJECT2/4/5 e mantendo INJECT1 fixo em 79,5 Sm³/d.

## Cobertura histórica observada

Entre os 666 registros históricos completos, INJECT2, INJECT4 e INJECT5 apresentam, cada um, 15 níveis solicitados distintos entre **34,5 e 99,5 Sm³/d**.

Contagens por nível são muito assimétricas. O nível 34,5 domina a exploração ampla (548 ocorrências por poço), enquanto 79,5 aparece em 26 e 99,5 apenas em uma ocorrência por poço.

Isso significa que existe amplitude de dados, mas não um desenho balanceado para identificação independente dos efeitos.

## Transferências pareadas já executadas

Há um conjunto particularmente informativo de **36 cenários históricos**:

- doadores: INJECT2, INJECT4 e INJECT5;
- receptores: INJECT3, INJECT6, INJECT7 e INJECT8;
- transferências: 10, 20 e 30 Sm³/d;
- total solicitado mantido em 636 Sm³/d;
- demais poços preservados no caso-base.

São 3 × 4 × 3 = **36 transferências**.

### Resultado agregado

| Transferência | Casos | Ganho FOPT mínimo | Ganho FOPT médio | Ganho FOPT máximo | Redução FWIT média |
|---|---:|---:|---:|---:|---:|
| 10 Sm³/d | 12 | +506,063 | +592,977 | +684,031 | −4.174,56 |
| 20 Sm³/d | 12 | +1.009,969 | +1.195,740 | +1.337,781 | −8.674,83 |
| 30 Sm³/d | 12 | +1.502,500 | +1.710,935 | +1.931,594 | −14.011,79 |

**Todos os 36 casos aumentaram FOPT e reduziram FWIT frente ao caso-base.**

O melhor caso individual dessa família foi a transferência de 30 Sm³/d de INJECT2 para INJECT7:

- INJECT2: 79,5 → 49,5;
- INJECT7: 79,5 → 109,5;
- FOPT: **504.897,21875 Sm³**;
- ganho: **+1.931,59375 Sm³**;
- FWIT: **2.259.103,50 Sm³**;
- redução de água: **−13.454,50 Sm³**.

## O que esses dados demonstram

Os 36 casos fornecem evidência observacional consistente de que, na vizinhança do caso-base:

> reduzir INJECT2/4/5 e transferir essa capacidade para INJECT3/6/7/8 melhora simultaneamente FOPT e FWIT nos cenários executados.

Isso sustenta fortemente a decisão de investigar INJECT2/4/5 como variáveis.

## O que esses dados NÃO demonstram

Esses experimentos não isolam os efeitos absolutos de INJECT2/4/5, porque cada redução de um doador ocorre simultaneamente com aumento de um receptor.

Portanto, eles identificam **efeitos líquidos de transferência**, não curvas independentes `FOPT=f(q2)`, `FOPT=f(q4)` ou `FOPT=f(q5)`.

Também não provam que:
- 34,5 seja ótimo para INJECT2/4/5;
- a relação continue monotônica fora dos níveis observados;
- interações entre os sete controles sejam desprezíveis;
- a PWL atual possa ser estendida simplesmente adicionando três coeficientes.

## Consequência para um MILP de 7 variáveis

A PWL atual foi calibrada com INJECT2/4/5 fixos. Para transformá-los em decisões, é necessária nova identificação física.

### Estratégia recomendada

**Fase E1 — identificar os três novos controles abaixo de 79,5.**

Como a oportunidade histórica concentra INJECT2/4/5 abaixo da base, o primeiro domínio exploratório pode ser limitado a:

- INJECT2/4/5 ∈ [34,5; 79,5] Sm³/d;
- INJECT1 fixo em 79,5;
- q3/q6/q7/q8 com limites atuais;
- capacidade total ≤636.

Essa escolha é provisória e deve ser aprovada cientificamente; 34,5 é limite da exploração histórica, não limite físico comprovado.

### Campanha mínima sugerida para isolamento dos novos efeitos

Para cada um de INJECT2, INJECT4 e INJECT5, executar casos **sem compensar a redução em outro poço**, mantendo os demais no caso-base.

Níveis sugeridos:
- 69,5;
- 59,5;
- 49,5;
- 34,5 Sm³/d.

Isso gera **12 novos casos OFAT** (3 poços × 4 níveis).

O caso-base 79,5 já existe, portanto não precisa ser repetido.

Objetivo desses 12 casos:
- medir efeito próprio de reduzir cada novo controle;
- verificar curvatura;
- decidir se uma relação linear, PWL simples ou outra forma é adequada;
- observar WBHP, realização e derating sem confundimento de redistribuição.

### Por que não propor imediatamente casos acima de 79,5

Há poucos dados independentes acima da base e a evidência histórica de melhor desempenho aponta para reduções, não aumentos, em INJECT2/4/5.

Logo, uma primeira extensão restrita a [34,5;79,5] reduz custo experimental e testa diretamente a hipótese sugerida pelos dados.

Se a análise dos 12 casos mostrar benefício em aproximar-se do limite superior ou comportamento não monotônico, uma segunda tranche poderá incluir níveis acima de 79,5.

## Interações

Os 12 casos OFAT seriam suficientes para **screening e identificação de efeitos principais**, mas não para demonstrar ausência de interação.

Depois deles, recomenda-se selecionar uma pequena tranche de pares entre:
- INJECT2/4/5;
- e os receptores mais relevantes INJECT3/6/7/8.

Os 36 históricos já ajudam a priorizar quais pares merecem confirmação controlada.

Essa segunda tranche deve ser desenhada somente após analisar os 12 casos OFAT.

## Relação com H3

Essa expansão cria um experimento naturalmente mais complexo:
- 7 decisões em vez de 4;
- maior acoplamento pela capacidade total;
- necessidade potencial de interações;
- maior espaço combinatório.

Por isso, após validação física do novo surrogate, ela pode servir como caso futuro para testar H3: se SDD/TDD passa a ter maior valor quando o problema de formulação se torna mais complexo.

## Recomendação

1. **Não executar OPM ainda.**
2. Tratar os 12 casos acima como **proposta de matriz mínima**, não como autorização.
3. Antes de qualquer execução:
   - confirmar limites físicos/operacionais de INJECT2/4/5;
   - revisar se 34,5 é admissível como limite inferior científico;
   - congelar a matriz;
   - definir teste reservado e critérios de validação.
4. Após aprovação de Henrique, executar a Fase E1 em perfil conservador e avaliar antes de ampliar.

