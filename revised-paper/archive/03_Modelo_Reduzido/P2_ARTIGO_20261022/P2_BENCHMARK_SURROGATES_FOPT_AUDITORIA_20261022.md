# Auditoria do benchmark RBF FOPT — 2026-10-22

## Escopo

Auditoria somente read-only do benchmark FOPT com 39 casos de calibracao e 12 casos P2-E3 como validacao de desenvolvimento. E2, P2R01-P2R08, C037-C044 e E4 nao foram lidos nem usados. Nenhuma simulacao OPM Flow, solver ou experimento novo foi executado.

## Causa do resultado extremo

A execucao historica importava `scipy.interpolate.RBFInterpolator`, mas nao o utilizava. As funcoes `rbf_fit()` e `rbf_pred()` resolviam apenas:

```text
(K + lambda I) w = y,  K_ij = ||z_i - z_j||^3
```

Para uma RBF cubica/polyharmonic spline global, faltavam o termo polinomial de grau 1 e as condicoes auxiliares `P.T @ w = 0`. Portanto, o resultado historico nao era um benchmark da RBF cubica padrao declarada.

## Classificacao

A execucao historica deve ser tratada como `implementation_under_review`/invalida para a afirmacao de RBF cubica padrao. Os arquivos historicos foram preservados e nao sobrescritos.

A versao corrigida implementa o sistema aumentado com cauda polinomial de grau 1. A implementacao manual e `scipy.interpolate.RBFInterpolator(kernel="cubic", degree=1)` concordam com diferenca maxima de `4,07e-10` no E3.

## Resultados reproduzidos

| Familia | Divisao | RMSE | MAE | bias | max_abs |
|---|---|---:|---:|---:|---:|
| RSM quadratica aditiva | LOO, n=39 | 219,226152 | 159,609982 | 27,137866 | 509,421047 |
| RSM quadratica aditiva | E3, n=12 | 725,542823 | 622,150203 | 622,150203 | 1401,724529 |
| RBF cubica corrigida | LOO, n=39 | 150,499104 | 109,701747 | 25,843581 | 408,305249 |
| RBF cubica corrigida | E3, n=12 | 1732,337199 | 1625,272897 | 1625,272897 | 2559,378001 |
| RBF historica incompleta | E3, n=12 | 117713,553053 | — | — | — |

O smoothing selecionado foi `0.0`, usando somente a grade avaliada nos 39 casos de calibracao. E3 nao foi usado para escolher smoothing ou familia.

## Interpretacao metodologica

- O resultado extremo historico foi causado por erro de implementacao/formulacao, nao pode ser usado como evidencia de inferioridade da RBF.
- Apos a correcao, a RBF ainda apresenta desempenho E3 pior que o RSM nesta validacao de desenvolvimento.
- O LOO corrigido favorece a RBF (`150,499` contra `219,226`), mas foi usado para escolher smoothing e, portanto, nao e uma estimativa independente apos tuning.
- O E3 permanece desenvolvimento; nao e teste final e nao permite concluir generalizacao.
- A hipotese RBF x RSM fica aberta, com evidencia diagnostica atual favoravel ao RSM no E3, sem escolha final de surrogate.
- A nota historica que chamava RBF de principal candidata nao e sustentada pelos resultados e foi neutralizada apenas na saida corrigida; o JSON/CSV historico permanece intacto.

## Auditoria dos agentes

- Euler: confirmou a necessidade do sistema aumentado, cauda polinomial e condicoes de momento.
- Gauss: separou erro de implementacao, escala, smoothing e compatibilidade com a arquitetura do P2.
- Fisher: confirmou a separacao 39/12, exigiu predicoes caso a caso e metricas completas.
- Newton: identificou import nao usado, sobrescrita potencial de casos/artefatos e ausencia de SSE/MSE/predicoes na versao historica.
- Popper: confirmou que nao se pode chamar RBF de principal candidata nem tratar E3 como teste independente.

Newton foi auditado pelo Orchestrator/Explore nesta sessao porque o catalogo de subagentes nao foi recarregado apos a criacao do arquivo `newton.agent.md`; a formalizacao do agente esta presente no workspace e requer recarregamento da janela para invocacao nominal.

## Arquivos produzidos ou preservados

Novos:

- `benchmark_surrogates_fopt_corrigido.py`
- `P2_BENCHMARK_SURROGATES_FOPT_CORRIGIDO.json`
- `P2_BENCHMARK_SURROGATES_FOPT_CORRIGIDO.csv`
- `P2_BENCHMARK_SURROGATES_FOPT_PREDICOES_CORRIGIDO.csv`
- este relatorio

Preservados sem sobrescrita:

- `benchmark_surrogates_fopt.py`
- `P2_BENCHMARK_SURROGATES_FOPT.json`
- `P2_BENCHMARK_SURROGATES_FOPT.csv`

Nenhum commit foi criado nesta tarefa.

## Proximo gate

Nao escolher o surrogate final, nao congelar RBF/RSM e nao abrir E4. Qualquer conclusao final deve aguardar protocolo de selecao aprovado, incluindo regra de tuning independente ou explicitamente limitada, e autorizacao de Henrique.
