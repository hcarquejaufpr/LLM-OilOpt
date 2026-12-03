# Análise do domínio admissível histórico — 22/10/2026

## Objetivo

Responder, usando **somente artefatos já existentes**, à pergunta:

> Existe algum cenário OPM já executado, admissível sob o mesmo espaço de decisão do MILP-PWL vigente, com FOPT superior ao caso-base de 502.965,625 Sm³?

Nenhuma nova simulação OPM, sessão LLM ou solução MILP foi executada.

## Domínio admissível vigente

Fonte do problema congelado: `05_Experimentos_LLM/CAMPANHA_CONFIRMATORIA_20261019/runs/CF01-A/shared/problema.json`.

- INJECT1 = 79,5 Sm³/d
- INJECT2 = 79,5 Sm³/d
- INJECT4 = 79,5 Sm³/d
- INJECT5 = 79,5 Sm³/d
- INJECT3 ∈ [59,5; 140,25] Sm³/d
- INJECT6 ∈ [59,5; 118,35] Sm³/d
- INJECT7 ∈ [59,5; 147,0] Sm³/d
- INJECT8 ∈ [59,5; 112,5] Sm³/d
- soma total solicitada ≤ 636 Sm³/d
- horizonte T = 3600 dias

WBHP permanece validação física externa e não foi usado como filtro adicional do MILP.

## Universo analisado

O arquivo `cenarios_reconstruidos.csv` contém 717 registros de fonte:

- 669 históricos;
- 48 da campanha controlada.

Entre os 669 históricos:
- 666 têm horizonte completo de 3600 dias;
- três são incompletos e permanecem fora do ranking;
- um dos 666 completos não possui todos os setpoints solicitados recuperáveis.

## Filtro dos 669 históricos

O primeiro requisito estrutural é manter simultaneamente INJECT1/2/4/5 em 79,5 Sm³/d.

Contagens nos 666 históricos completos:

| Requisito | Registros que atendem |
|---|---:|
| INJECT1 = 79,5 | 649 |
| INJECT2 = 79,5 | 26 |
| INJECT4 = 79,5 | 26 |
| INJECT5 = 79,5 | 26 |
| **INJECT1/2/4/5 simultaneamente = 79,5** | **2** |

A conclusão é robusta a tolerâncias numéricas de ±0,01 e ±0,1 Sm³/d: continuam existindo apenas dois registros.

Os dois registros são:

| Fonte | Caso | q3 | q6 | q7 | q8 | Qtotal solicitado | FOPT OPM | FWIT |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `egg-manual-17` | `s00_base` | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 502.965,625 | 2.272.558,00 |
| `resultados` | `egg-baseline` | 79,5 | 79,5 | 79,5 | 79,5 | 636 | 502.965,625 | 2.272.558,00 |

Eles representam **a mesma política física**, registrada em duas fontes. Portanto:

- políticas históricas admissíveis distintas: **1**;
- essa política é exatamente o **caso-base / vetor ótimo MILP vigente**;
- não existe, nos 669 históricos, alternativa admissível observada que supere 502.965,625 Sm³.

## Cruzamento com a campanha controlada

A campanha controlada foi construída posteriormente com INJECT1/2/4/5 fixos em 79,5 e os quatro controles livres dentro do domínio estudado. A auditoria técnica já consolidada registra 48 casos válidos.

O maior FOPT controlado foi:

- **C038** — q3/q6/q7/q8 = 76/80/84/78 Sm³/d;
- Qtotal solicitado = 636 Sm³/d;
- FOPT OPM = **502.958,84375 Sm³**.

Comparação com o caso-base:

- caso-base: 502.965,625 Sm³;
- C038: 502.958,84375 Sm³;
- diferença base − C038 = **6,78125 Sm³** (~0,00135%).

Essa diferença é muito menor que os erros típicos de validação da PWL e não sustenta uma alegação de superioridade física robusta da base sobre C038. Contudo, **nenhum dos 48 casos controlados observados supera numericamente o caso-base**.

## Conclusão

A evidência OPM já existente sustenta a seguinte afirmação delimitada:

> **Dentro do espaço de decisão vigente e entre as políticas OPM já executadas e observadas, não foi encontrado cenário admissível com FOPT superior ao caso-base de 502.965,625 Sm³.**

Isso resolve a pergunta de triagem histórica, mas **não prova ótimo físico global do reservatório**. O conjunto de simulações é finito; o ótimo do MILP permanece ótimo da aproximação PWL, e a ausência de cenário observado superior não exclui uma política contínua não amostrada que possa melhorar o OPM.

A leitura correta é, portanto:

1. o MILP-PWL vigente escolheu o mesmo vetor do caso-base;
2. esse vetor é o melhor FOPT observado no conjunto admissível existente;
3. a diferença de 455,113 Sm³ entre MILP previsto e OPM é erro de aproximação, não ganho;
4. a exploração histórica ampla mostra políticas melhores, mas fora do espaço de decisão congelado;
5. não há justificativa, a partir desta triagem, para nova simulação OPM apenas para “confirmar” o caso-base.

## Implicação científica

Para demonstrar ganho operacional futuro, será necessário **ampliar ou alterar conscientemente o espaço de decisão** (por exemplo, liberar poços hoje fixos) e então reconstruir/validar o modelo reduzido correspondente. Isso é uma nova pergunta de pesquisa, não correção do solver atual.
