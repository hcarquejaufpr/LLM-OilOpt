# Dataset consolidado — rodada autônoma

Responsável: Gauss/Bernoulli (consolidação); verificação de métricas de Fisher. Fontes originais preservadas. Nenhum Flow ou solver executado nesta frente. Não há nova decisão metodológica.

## Separação dos usos existentes

- `calibracao_teste_fopt.csv`: 122 cenários originais; reproduz exatamente o split já implementado em `avaliar_aproximacoes_fopt.py`: SHA256(`origem/scenario_id`) módulo 5 = 0 → teste; demais → calibração. 97 calibração, 25 teste. Não se criou outro split.
- `validacao_fisica_robustez.csv`: ótimo reduzido como validação física; P1/P2/P3 como robustez local. Classificação decorre dos diretórios e finalidade já existente; não converte estes quatro pontos em teste independente ou novo treino.
- `pocos_validacao_fisica_robustez.csv`: 32 registros caso × poço com vazão solicitada, realizada final, mínima amostrada, média das 120 amostras, WBHP máxima/final e contagens. Média amostral não é integração temporal. Contagens não são duração exata.
- `fontes_sha256.csv`: integridade dos arquivos efetivamente usados; `verificacao_dataset.json`: métricas reproduzidas.

Reprodução: `cd ~/Pesquisa_Mestrado && python3 03_Modelo_Reduzido/rodada_noturna/consolidar_dataset.py`. Requer módulo local de leitura `opm.io.ecl`, disponível em Python do sistema. Apenas lê sumários existentes; não chama OPM Flow. O script escreve exclusivamente nesta pasta.

## Resultado computacional observado

Resultados em 3.600 dias, sistema METRIC declarado nos decks: FOPT/FWIT/FWPT em m³; vazões em m³/dia; WBHP em bar.

| Caso | FOPT PWL no próprio ponto | FOPT OPM | Erro absoluto | Erro percentual |
|---|---:|---:|---:|---:|
| Ótimo | 503098.263592 | 502896.718750 | 201.544842 | 0.040076786% |
| P1 | 503082.787618 | 502831.031250 | 251.756368 | 0.050067787% |
| P2 | 503033.875229 | 502822.875000 | 211.000229 | 0.041963132% |
| P3 | 503050.177373 | 502853.250000 | 196.927373 | 0.039161997% |

Erro = |PWL(q do caso) − OPM(q do caso)|; percentual = erro / |OPM| × 100. MAE teste FOPT = 82.5130328 m³; MAPE teste = 0.016313043%. Os quatro novos registros foram conferidos por leitura direta dos SMSPEC/UNSMRY originais, não só pela transcrição dos resumos.

**Inconsistência encontrada:** `extrair_resultados.py` original usa `pred=503098.3` em todos os quatro casos. Portanto, os erros antigos de P1/P2/P3 comparam o OPM perturbado à previsão do ótimo, e não à previsão PWL do próprio ponto. O CSV conserva `FOPT_MILP_fonte` e separa `FOPT_PWL_no_ponto`; os originais não foram alterados. O valor rotulado FOPT_MILP é a previsão de função aproximada, não um resultado físico.

**Interpretação conservadora:** ótimo tem FOPT OPM maior que os três vizinhos verificados (diferenças 65.6875, 73.84375 e 43.46875 m³). Isso sustenta apenas robustez local observada nas três perturbações; não demonstra ótimo físico global, intervalo de confiança ou generalização.

## Domínio e ressalvas físicas

Domínio retangular observado: q3 ∈ [59.5,140.25], q6 ∈ [59.5,118.35], q7 ∈ [59.5,147], q8 ∈ [59.5,112.5] m³/d. **q3 = 59.5 é limite inferior calibrado; não autoriza extrapolar abaixo desse valor.** Fixos INJECT1/2/4/5 =79.5 na otimização; capacidade solicitada total =636. Os quatro casos respeitam o domínio retangular e a capacidade. Margens por coordenada não provam suporte estatístico conjunto em toda a caixa.

**Evidência física:** INJECT6 e INJECT8 atingem WBHP=420 bar em todos os quatro casos; vazão final recupera a solicitada, mas há déficit transitório amostrado. No ótimo, mínimas de 75.860954 e 66.646088 m³/d, para solicitações 93.75 e 91.125. INJECT1 também atinge 420 bar. Não concluir satisfação contínua da vazão a partir da última amostra; manter WBHP como ressalva operacional. Limite WBHP_final não representa WBHP_max.

## Qualidade e limites da calibração

- Chaves origem/cenário: 122 únicas, nenhuma linha inválida nos campos de ajuste. Há 119 vetores de oito vazões únicos: três pares de duplicatas de controle, todos dentro de calibração, nenhum duplicado de controle cruza calibração/teste. O split por nome não assegura independência entre cenários semelhantes.
- 121/122 cenários de calibração/teste variam pelo menos um dos INJECT1/2/4/5, enquanto a otimização fixa todos em 79.5. O proxy usa apenas q3/q6/q7/q8: efeitos omitidos podem ficar confundidos com essas quatro variáveis. Reportar como limitação de validade; não corrigir a metodologia silenciosamente.
- Breakpoints da PWL são medianas calculadas sobre todos os 122 vetores, incluindo os 25 de teste. Isso usa informação das explicativas de teste no pré-processamento; não há alvo de teste no ajuste dos coeficientes, mas o teste não é inteiramente intocado. Preservado para reprodução; split mais rigoroso exige decisão/novo ajuste separado.
- R² original =0.998066411 usa média de calibração no denominador; R² convencional centrado na média do próprio teste =0.997941894. Não chamar ambos pela mesma definição sem explicitar.
- `resolver_milp_reduzido.py` utiliza `scipy.optimize.linprog` com variáveis contínuas e epígrafo PWL côncavo. Resultado histórico é LP; nome de arquivo não comprova uso de variáveis inteiras/SOS2. A auditoria MILP independente em outra frente deve ser citada separadamente.
- Este consolidado não substitui a base WBHP completa (666 séries completas) nem recalibra pressão. Não se mesclaram automaticamente os splits WBHP e FOPT: têm populações/chaves e objetivos diferentes.

## Pendências

**Sem decisão automática:** confirmar protocolo de teste, tratamento de repetidos e efeitos dos quatro injetores omitidos antes de chamar este conjunto de benchmark final congelado. Dados estão consolidados para inspeção, não transformados em ground truth científico geral.

**Sem necessidade de nova execução OPM para esta entrega:** todas as leituras e cálculos acima reproduzem resultados existentes. Validação mais ampla ou ajuste de restrição WBHP depende do desenho escolhido por Henrique; não executar cenários nesta rodada.
