# Parecer Newton — proveniência e coerência da revisão de déficit/WBHP

30/11/2026. Auditoria documental e aritmética independente. Não foram executados OPM Flow, ajuste, refit, campanha LLM ou otimização de política. Fontes e manuscrito preservados. O programa principal usa programação linear apenas para verificar pertencimento geométrico ao fecho convexo; o resultado também tem certificado algébrico simples abaixo.

## Testes e achados

| Artefato | Teste | Achado | Impacto e validade |
|---|---|---|---|
| `P2_CAMADA1_MODELOS.json` e JSON público N2 | Comparação dos dicionários de coeficientes, por poço e nome de variável | Identidade exata dos coeficientes refit51 | A expressão implementada não é novo ajuste |
| `analisar.py`, `dados_poco_cenario.csv` | Recalcular independentemente todos os déficits contínuos dos51 e clipping, sem importar funções do código | Maior diferença numérica =0 nas408 linhas | Reprodução aritmética confirmada |
| `regimes_clipping.csv` | Recontagem dos sinais e comparação a q | Cal51:220 baixos,188 médios,0 altos; negativos67; zeros153. N0/N1 e N2:25 baixos,15 médios,0 altos; negativos10; zeros15, em40 linhas por grupo | d=0 contado no baixo; não é caso negativo. Regime alto não observado |
| `MANIFESTO_FONTES.json` | SHA-256 recalculado para todas as19 fontes nele enumeradas |19/19 correspondem no instante da conferência | Integridade dos arquivos de entrada usados; não certifica toda a árvore do repositório |
| `dados_poco_cenario.csv` × `DARCY_DADOS_FISICOS.csv` | Junção grupo/caso/poço e igualdade de médias OPM e WBHP |408+40+40 chaves iguais; diferenças máximas de r_OPM e WBHP =0 | Duas extrações independentes reproduzem física tabulada |
| `dominio_calibracao.csv` e `extrapolacao.csv` | Conferir q com limites solicitados, r com limites realizados | Totais solicitados556–636; realizados556–632,276864. PolíticasP1–P3 abaixo de ambos os totais. q7=147 excede máximo139,5 em P4/P5 N0/N1 e P5 N2; q3=140,25 excede139,5 em P5 N2 | Correta separação solicitado/realizado; dentro de domínio do benchmark não significa dentro do domínio de ajuste |
| Figuras01–04 | Inspeção dos arquivos raster e metadados | PNGs2130×840/900/870/900, resolução registrada299,9994 dpi; SVGs gerados separadamente | Satisfaz300dpi nominal; SVG é vetorial |

N0/v3 e N1 usam referência idêntica segundo o parecer Gauss e a comparação dos vetores no programa. Resultados N2/P1/P2 reutilizam a física de N0/N1. As80 linhas de políticas não são80 simulações nem replicações independentes.

## Certificado de extrapolação conjunta

Nos51 cenários, as sete colunas variáveis q2…q8 têm **posto afim7**: não se trata de degenerescência dimensional do conjunto de entrada. O programa de pertinência retorna exterior para todas as dez políticas de referência.

Há uma prova direta, independente desse programa: a menor soma solicitada q2+q4 nos51 é **89,0 Sm³/d**, e a maior159,0. Qualquer combinação convexa dos51 preserva q2+q4≥89,0. Todas as políticas N0/N1 e N2 têm q2=q4=34,5, portanto **q2+q4=69,0**, violando esse limite de suporte conjunto por **20,0 Sm³/d**.

Consequentemente, até N2/P4, cujos totais e componentes solicitados estão dentro dos respectivos intervalos marginais, está fora do fecho convexo dos vetores solicitados usados no ajuste. Esta é uma caracterização de cobertura geométrica; não demonstra erro de predição ou inviabilidade física. Tampouco o fato de um ponto estar dentro do fecho provaria validade física ou interpolação de todas as variáveis derivadas.

## Relação com WBHP

As contagens Darcy e principal coincidem:150/408 déficits positivos à tolerância10⁻⁴ Sm³/d, todos com WBHP máximo exatamente420 à precisão tabulada; oito pares adicionais apenas próximos de419,9 sem déficit significativo. Cada grupo de políticas tem11/40 pares com déficit significativo e todos atingem420.

O máximo de pressão resume todo o horizonte. Isso não prova simultaneidade instante a instante, exclusividade causal, nem que o clipping imponha WBHP. A afirmação defensável é associação observada e representação indireta, empírica, condicionada ao estudo. O clipping só limita r a[0,q].

## Correções durante a revisão

Foram comunicadas duas ressalvas ao Orchestrator e verificadas como corrigidas no código final:

1. Não converter contagem de relatórios próximos de419,9 em dias multiplicando por30 sem comprovar uniformidade temporal. `near_days` das políticas agora permanece ausente; o painel de exposição usa somente dias diretamente tabulados nos51.
2. Avaliar curvas condicionais diretamente por `pred_features(total, requested, well)`, sem construir um vetor artificial com vazões igualmente distribuídas que poderia violar domínios individuais. As curvas são cortes analíticos em variáveis suficientes, não novas políticas.

Na figura04b há coincidência de políticas em muitas coordenadas e os marcadores posteriores podem ocultar os anteriores. A legenda/caption deve informar coincidência e identificar triângulos=N0/N1, quadrados=N2. Barras cinzas são intervalos marginais, não região conjunta de validade. Na figura04a os segmentos entre políticas apenas auxiliam a leitura do conjunto discreto; não são fronteira contínua fisicamente validada.

## Limites da auditoria e decisão

A conferência sustenta a reprodutibilidade aritmética e a coerência das fontes usadas nesta revisão; não constitui nova certificação global dos benchmarks, equivalência de formulações ou validade de toda a história experimental. O exame dos hashes não prova procedência externa do deck. As tabelas de erro de ajuste não são testes independentes. O artigo permanece reservado à incorporação autorizada por Henrique.
