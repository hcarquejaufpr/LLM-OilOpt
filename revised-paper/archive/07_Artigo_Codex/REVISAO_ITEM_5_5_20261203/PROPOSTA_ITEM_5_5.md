# Proposta de redação para o item 5.5

Texto candidato, separado do manuscrito. As designações “Figura A” e “Figura B” devem receber a numeração definitiva do artigo. N0/N1 identifica a formulação matemática original; N2, a ampliada. Essa identificação não representa uma comparação entre condições experimentais com LLMs.

## Redação proposta

A Figura A compara as previsões do modelo reduzido e os resultados do OPM Flow para as formulações original (N0/N1) e ampliada (N2). O maior desvio relativo de FOPT foi 2,292%, em P1; para FWIT, os maiores módulos foram 1,214% e 0,991%, respectivamente. Esses desvios não garantem atendimento aos orçamentos: P1–P3 ultrapassaram os limites de FWIT em ambas as formulações, enquanto P4–P5 os atenderam. Em relação ao caso-base nominal, P5 elevou FOPT em 1,371% e 1,275%, reduzindo FWIT em 2,782% e 2,302%, respectivamente. O ganho marginal físico de P4 para P5 foi de apenas 819,44 e 802,31 Sm³ de óleo, para acréscimos de 62.815 e 70.370,75 Sm³ de água. O retorno marginal diminuiu em todas as transições de N2; em N0/N1, houve aumento intermediário entre P3 e P4, sem contrariar o baixo retorno da última transição.

Esses resultados exigem cautela quanto à extrapolação: P1–P3 têm vazão total solicitada inferior à faixa calibrada de 556–636 Sm³/d, e todas as políticas estão fora do fecho convexo multidimensional dos 51 cenários. A cobertura da faixa total ou dos intervalos individuais não assegura cobertura conjunta. Assim, a validação física é necessária, e a otimalidade do MILP não implica ótimo físico global.

Na comparação operacional da formulação original, as distribuições otimizadas produziram entre 0,014% e 1,443% mais óleo que as de mínima dispersão, com FWIT igual em P1 e reduções de 0,209% a 2,975% em P2–P5 (Figura B). O pareamento conserva o total solicitado, não o volume realizado. Como o comparador não impõe o orçamento de FWIT, excedido fisicamente em P1–P4, essa vantagem conjunta observada não demonstra um efeito causal isolado da alocação nem compara alternativas sempre factíveis sob o mesmo orçamento.

As sete simulações complementares de N2 — seis vetores provenientes das LLMs e uma repetição da referência P5 — completaram 3.600 dias e respeitaram WBHP ≤ 420 bar, com tolerância de 0,001 bar. A repetição reproduziu exatamente FOPT e FWIT de P5; entre os vetores selecionados e suas referências físicas, as maiores diferenças absolutas foram 5,5 Sm³ de óleo (0,001092%) e 31,25 Sm³ de água (0,001603%). Isso documenta repetibilidade dos indicadores e pequena sensibilidade numérica nos casos examinados, sem demonstrar equivalência geral. O orçamento de FWIT foi atendido em quatro das sete execuções, correspondentes a P4 e P5; as violações em P1–P3 também ocorrem nas referências e não devem ser atribuídas às LLMs.

## Legendas propostas

**Figura A –** Previsões e resultados físicos das políticas P1–P5 nas formulações original (N0/N1) e ampliada (N2): (a) produção acumulada de óleo (FOPT) em função da injeção acumulada de água (FWIT), incluindo o caso-base nominal; (b) desvios percentuais, definidos por 100 × (OPM − previsto)/previsto. Marcadores vazados representam previsões; preenchidos, resultados físicos. As linhas apenas conectam políticas; pontos coincidentes são mantidos nas coordenadas originais. Resultados completos e excedentes de FWIT constam do suplemento S1 (Elaborado pelos autores, 2026).

**Figura B –** Variações de FOPT e FWIT das distribuições otimizadas em relação às de mínima dispersão, na formulação original, calculadas por 100 × (otimizada − mínima dispersão)/mínima dispersão. A comparação mantém o mesmo total solicitado; valores negativos de FWIT indicam menor volume realizado. O comparador não impõe o orçamento de FWIT. Resultados completos constam do suplemento S2 (Elaborado pelos autores, 2026).

## Notas para a decisão editorial

- Substituir as Tabelas 5 e 6 pelas Figuras A e B e remeter os valores completos aos suplementos S1 e S2. A informação numérica permanece disponível, inclusive vazões individuais, pressões, horizonte e excedentes de FWIT.
- O suplemento S3 discrimina as sete execuções complementares; sua contagem não deve ser confundida com sete políticas independentes.
- Todos os cálculos usam os números registrados nas fontes, sem arredondamento intermediário. O arredondamento acima é exclusivamente de apresentação. Os percentuais de previsão conservam o sinal OPM menos modelo e o denominador modelo, coerentes com as diferenças registradas nas consolidações.
- A figura de mínima dispersão se refere exclusivamente a N0/N1. A comparação N2 versus mínima dispersão não foi criada.
- A extensão efetivamente economizada em páginas depende da diagramação do manuscrito final, ainda não fornecido. Não foi estimada uma redução percentual sem essa conferência.
