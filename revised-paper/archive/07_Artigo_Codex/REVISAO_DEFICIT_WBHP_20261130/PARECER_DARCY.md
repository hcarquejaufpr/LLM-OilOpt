# Parecer Darcy — déficit observado e WBHP

Data: 30/11/2026. Somente análise de resultados existentes; nenhum OPM, solver, ajuste, conjunto reservado ou manuscrito executado/modificado. Código: `analise_darcy.py`; junção auditável: `DARCY_DADOS_FISICOS.csv`; contagens: `DARCY_RESUMO.json`.

## Evidência e unidades

Raiz abreviada B = `03_Modelo_Reduzido/P2_ARTIGO_20261022/`.

- IDs elegíveis: B`P2_CAMADA1_DATASET.csv`, 51 casos, 408 pares caso–injetor. A junção do script exige unicidade e igualdade de todas as 408 médias realizadas com o dataset.
- Fonte Stage2: `03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/REQUESTED_VS_REALIZED.csv`, somente os 27 IDs do dataset, colunas `requested_m3_d`, `realized_mean_m3_d`, `WBHP_max_bar`, `time_ge419_9_days_approx`.
- Fontes E1/E3: B`P2_E1_REQUESTED_VS_REALIZED.csv` e B`P2_E3_REQUESTED_VS_REALIZED.csv`, 12 IDs cada, colunas `requested`, `realized_mean`, `WBHP_max`, `time_ge419_9_days`.
- N0/N1: B`VALIDACAO_FISICA_POS_OTIMIZACAO_P2_V3_20261025/TABELA_VAZOES.csv`, 40 pares política–injetor, com `q_requested`, `r_OPM_mean`, `r_predicted`, `WBHP_max`. N1 é extensão equivalente N0 no benchmark; confirmar a identidade dos vetores na fonte N1 antes de transportar esta física a qualquer realização A/B.
- N2: `05_Experimentos_LLM/P2_COMPLEMENTAR_MUNDI/validacao_fisica_n2/resultados.json`. P1/P2 têm estado `reused`; P3/P4/P5 `finished`. Cada `physical` contém horizonte 3.600 dias, 120 amostras, média temporal de WWIR e máximo de WBHP. Setpoints: `casos/P{3,4,5}/POLITICA_P2_V3.json`; P1/P2 são os vetores físicos anteriores reutilizados.
- `WCONINJE` em `validacao_fisica_n2/casos/P3/SCHEDULE_NEW.INC`, linhas 1–9, prescreve `RATE`, setpoints individuais e pressão limite 420 em todos os injetores. `executar_validacao_p2_v3.py`, linhas 155–190, documenta a extração e nomenclatura de unidades Sm³/d e BARSA. Não confundir bar absoluto com pressão manométrica.

## Grandezas comparáveis

O alvo físico é a média temporal ponderada da injeção no horizonte, não a vazão final:

\[
\bar r_i^{OPM}=\frac1T\sum_{k=1}^{K}(t_k-t_{k-1})WWIR_i(t_k),\quad
\Delta_i^{obs}=q_i-\bar r_i^{OPM},\quad T=3600\ d.
\]

A quadratura usa valores no fim de cada intervalo de relatório. Fontes: `camada1_derating.py`, linhas 29–65; `run_p2_e1.py`, linhas 38–47; `p2_e3.py`, linhas 88–99; `consolidar_etapa2.py`, linhas 71–82. O dataset trunca o alvo por injetor a `max(0,q-r)` antes do ajuste; esta análise física conserva o resíduo assinado para distinguir precisão numérica de déficit.

A soma das médias WWIR e `FWIT/T` são medidas diferentes por causa da quadratura e das precisões dos resumos; usar a primeira para comparações com a camada 1. Por exemplo, N2/P4 soma WWIR = 597,3032875061 Sm³/d, mas FWIT/T = 597,1840972222 Sm³/d. Não atribuir essa diferença a descumprimento de pressão ou erro adicional do modelo reduzido.

## Associação observada

Critério descritivo de déficit positivo: `q−r > 10⁻⁴ Sm³/d`, compatível com a tolerância usada historicamente para detectar derating no código Stage2. Critério de proximidade ao limite: máximo de WBHP ≥419,9 BARSA, herdado das extrações. Ambos são critérios desta tabulação, não novos critérios de aceitação científica.

| Grupo | n poço–caso | Déficit positivo | WBHP≥419,9 | Ambos | Déficit sem proximidade | Proximidade sem déficit | Nenhum |
|---|---:|---:|---:|---:|---:|---:|---:|
| Calibração refit-51 | 408 | 150 | 158 | 150 | 0 | 8 | 250 |
| N0/N1, P1–P5 | 40 | 11 | 11 | 11 | 0 | 0 | 29 |
| N2, P1–P5 | 40 | 11 | 11 | 11 | 0 | 0 | 29 |

Nos 51 casos, 150 pares têm máximo exatamente 420 dentro de tolerância 10⁻⁶ BARSA; os 8 adicionais são apenas próximos do limite e não apresentam déficit >10⁻⁴. Distribuição dos déficits positivos por injetor: INJECT1=50, INJECT3=13, INJECT6=35, INJECT7=14, INJECT8=38; INJECT2/4/5=0. Dos 8 casos próximos sem déficit, 1 é de INJECT6 e 7 de INJECT7.

Não há excesso de realização significativo: menor resíduo assinado na calibração = −1,5258789×10⁻⁶ Sm³/d; N0/N1 = −2,1445282×10⁻⁶ e N2 = −2,1496650×10⁻⁶. São magnitudes compatíveis com arredondamento de summary; não chamar de déficit físico negativo. Déficit máximo observado na calibração = 7,844152387 Sm³/d.

| Política | N0/N1: déficit total observado, Sm³/d | N0/N1: injetores a 420 | N2: déficit total observado, Sm³/d | N2: injetores a 420 |
|---|---:|---|---:|---|
| P1 | 0,000000859 | nenhum | 0,000000859 | nenhum |
| P2 | 1,000805907 | 8 | 1,000805907 | 8 |
| P3 | 8,894715174 | 7,8 | 7,706464779 | 7,8 |
| P4 | 21,115935127 | 1,6,7,8 | 15,312896189 | 1,3,7,8 |
| P5 | 22,079080359 | 1,3,7,8 | 19,266780696 | 1,3,7,8 |

Valores totais usam soma dos resíduos assinados. P1 é efetivamente sem déficit à tolerância adotada. O máximo individual de déficit nas políticas é 11,103382874 Sm³/d em N0/N1 e 10,920886167 em N2.

A correlação descritiva de Pearson entre déficit médio observado e WBHP máximo vale 0,442893805 (refit51), 0,548026517 (N0/N1) e 0,541646783 (N2). Ela tem utilidade limitada: pressão máxima satura em 420, os dados repetem os mesmos poços/casos e não são observações independentes; não calcular significância como se n=408 fosse amostra independente. Recomenda-se preferir a tabela de contingência e a figura de dispersão, sem transformar essas correlações em resultado central.

## Interpretação física e limites

**Fato:** os decks prescrevem simultaneamente taxa e limite de pressão; todos os déficits positivos tabulados coexistem, no mesmo par poço–caso, com WBHP próximo de 420. Nas políticas todos os 11 pares com déficit positivo atingem máximo 420, em ambas as formulações.

**Inferência sustentada:** a camada de déficit aprende uma redução média de entrega compatível com efeitos dos limites operacionais presentes nas simulações, incluindo WBHP=420. Ela pode representar indiretamente esse padrão, condicionado ao deck, horizonte e domínio usados.

**Não demonstrado:** decomposição causal exclusiva do déficit por WBHP; identificação de quanto mudaria a vazão ao remover/aumentar o limite; equivalência entre a regressão do déficit e uma restrição hidráulica; garantia de que a predição respeita WBHP para toda decisão. Os resultados agregados não mostram simultaneidade em cada passo de tempo nem o código de controle ativo. Seria necessário examinar séries existentes e estados de controle para fortalecer a atribuição temporal; um contrafactual de pressão não consta desta análise e exigiria autorização para nova simulação.

**Distinção matemática:** clipping limita o déficit a [0,q] e portanto a vazão realizada prevista a [0,q]. Essa propriedade não impõe WBHP≤420; a variável WBHP não está no MILP e não pode ser recuperada univocamente de um déficit médio. O uso de “restrição de WBHP implicitamente garantida” excederia a evidência.

**Limitação amostral:** são dados de ajuste/de desenvolvimento, não validação independente da primeira camada; a associação refit51 descreve o próprio universo que originou o ajuste. N2/P1/P2 reutilizam as simulações N0/N1 e não acrescentam replicações físicas independentes. As 80 linhas de políticas não correspondem a 80 simulações independentes.

## Recomendação editorial

Priorizar uma figura da relação déficit observado–WBHP máximo com painel/cores por conjunto, indicando a linha 420 e explicitando nas legendas que cada ponto resume 3.600 dias. Uma nuvem horizontal em 420 descreve a saturação e não uma lei funcional linear. Acrescentar em tabela ou texto a contingência 150/408 e 11/40. Deixar correlações e detalhamento por poço no suplemento. A comparação solicitado–realizado deve usar `r_OPM_mean`; `WWIR_final` pode voltar ao setpoint após a pressão ter limitado a injeção em outros períodos.

Gate necessário: aprovação de Henrique para incorporar qualquer redação/figura ao manuscrito; nenhuma alteração de modelo ou novo OPM é necessária para esta descrição qualificada.
