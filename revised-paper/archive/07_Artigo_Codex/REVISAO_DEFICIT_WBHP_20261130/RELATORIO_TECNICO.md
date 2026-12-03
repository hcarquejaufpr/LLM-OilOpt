# Primeira camada do modelo reduzido: déficit, clipping, WBHP e domínio

30/11/2026. Análise retrospectiva dos artefatos existentes, preparada para a revisão dos itens 4.2/4.3. Não modifica artigo, coeficientes, benchmark, protocolo nem resultados. Não houve execução OPM, nova campanha LLM ou reajuste. As propostas editoriais dependem da avaliação de Henrique.

## Síntese dos resultados

1. O déficit bruto é uma regressão das vazões **solicitadas** normalizadas, não uma função de pressão. Somente INJECT3 tem termos quadráticos; os demais modelos são afins ou identicamente nulos.
2. O clipping projeta a predição do déficit em [0,qᵢ]. Ele impede vazão modelada negativa ou superior à solicitada; **não impõe nem garante WBHP≤420 bar**.
3. Nos 51 cenários há 67 predições brutas negativas entre 408 pares cenário–injetor; nenhuma supera a respectiva solicitação. Nas cinco políticas há 10 valores estritamente negativos entre 40 pares por formulação; em N0/N1, um é zero numérico de ordem 10⁻¹⁵. A PWL não altera essas contagens.
4. Há associação observada forte entre déficit de entrega e limite de pressão: os 150/408 pares de calibração com déficit observado >10⁻⁴ Sm³/d atingem 420 bar; em cada família de políticas, os 11/40 pares com déficit também atingem 420. Os agregados não identificam causalidade exclusiva.
5. A cobertura dos 51 cenários é 556–636 Sm³/d de total solicitado e 556–632,276864 Sm³/d de soma das médias realizadas. P1–P3 extrapolam inferiormente ambos os intervalos. Há extrapolações individuais em políticas de maior injeção, detalhadas abaixo.
6. Todas as políticas estão fora do fecho convexo dos vetores solicitados de calibração, inclusive N2/P4, que está dentro dos intervalos marginais. O domínio matemático do MILP é mais amplo que a cobertura empírica.

## Fontes e escopo

Abreviações: B = `03_Modelo_Reduzido/P2_ARTIGO_20261022/`; C = `05_Experimentos_LLM/P2_COMPLEMENTAR_MUNDI/`. Todos os caminhos abaixo são relativos à raiz do repositório.

| Finalidade | Fonte primária |
|---|---|
| IDs e vazões dos 51 | B`P2_CAMADA1_DATASET.csv` |
| Ajuste, normalizações, clipping | B`camada1_derating.py`, funções `dataset`, `feat`, `fit`, `pred` |
| Coeficientes finais | B`P2_CAMADA1_MODELOS.json`, `models.*.coefficients` |
| Grafo PWL e semântica vigente | C`N2/shared/problema_p2_public.json` e especificação original B`P2_PWL_SOS2_MILP_ESPECIFICACAO.json` |
| Referência N0 | `05_Experimentos_LLM/P2_V3_20261023/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json` |
| Referências N1 e N2 | C`N{1,2}/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json` |
| Física dos 27 casos Stage2 | `03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/REQUESTED_VS_REALIZED.csv`, somente IDs dos 51 |
| Física E1/E3 | B`P2_E{1,3}_REQUESTED_VS_REALIZED.csv` |
| Física P1–P5 N0/N1 | B`VALIDACAO_FISICA_POS_OTIMIZACAO_P2_V3_20261025/execucoes/P*/RESULTADO_OPM.json` e `TABELA_VAZOES.csv` |
| Física N2 existente | C`validacao_fisica_n2/P{1,…,5}.json` e `resultados.json` |

Os 51 são 27 Stage2 + 12 E1 + 12 E3. A seleção usou 39 casos e avaliação de desenvolvimento E3; após seleção, os 51 entraram no ajuste final. Não são 51 observações de validação independente. Não foram abertos resultados de conjuntos reservados. A fonte tabular Stage2 contém também outros papéis; a análise retém exclusivamente os IDs elegíveis.

N0/v3 e N1 têm referência idêntica byte a byte (SHA-256 `bc3892927da9d3b44e46a72933e38b40a57df7fdf986bf464699eaa886a4ed39`). Assim, são agrupados como N0/N1. Esta análise trata das **políticas de referência**, não de todos os vetores produzidos pelas LLMs. N2 mantém coeficientes e acrescenta restrições experimentais de grupo: q₆+q₇+q₈≤300, limiar 90 e no máximo dois regimes altos; não introduz pressão no MILP. Os binários desses regimes operacionais são distintos dos regimes de clipping.

Os SHA-256 dos arquivos consumidos pela análise principal e as versões do ambiente estão em `MANIFESTO_FONTES.json`; `analisar.py` confere que as fontes mantêm os mesmos hashes ao término. Os pareceres Gauss, Darcy e Newton documentam verificações independentes. O manuscrito local Rev2 foi consultado apenas para contextualizar a proposta, sem edição; sua numeração interna remete a 3.2/3.3, embora o pedido se refira a 4.2/4.3. A identificação editorial final deve seguir a versão corrente do autor.

## 1. Grandezas e expressão exata

Para distinguir o total dimensional da variável normalizada denominada `Q` nos arquivos, adota-se aqui:

\[
 S=\sum_{j=1}^{8}q_j,\quad U=\frac{S-600}{20},\quad x_i=\frac{q_i-80}{20}.
\]

qᵢ, rᵢ e dᵢ têm unidade Sm³/d; U e xᵢ são adimensionais. Os valores 600, 80 e 20 são constantes de referência e escala, não parâmetros estimados. As expressões finais são:

\[
 d_i(q)=a_i+b_ix_i+c_iU+e_ix_i^2+f_iU^2.
\]

| Injetor i | aᵢ | bᵢ | cᵢ | eᵢ | fᵢ |
|---|---:|---:|---:|---:|---:|
| 1 | 1.1713666838726333 | 0 | 0.595529655325077 | 0 | 0 |
| 2 | 0 | 0 | 0 | 0 | 0 |
| 3 | -0.015303143431095477 | 0.19911165548663023 | -0.006664634656562543 | 0.17884392421295806 | 0.019654062343378798 |
| 4 | 0 | 0 | 0 | 0 | 0 |
| 5 | 0 | 0 | 0 | 0 | 0 |
| 6 | 1.237674360935837 | 2.0895406180704765 | 0.1880912450856571 | 0 | 0 |
| 7 | 0.5982398897849602 | 1.3233182936757202 | -0.012674986258828236 | 0 | 0 |
| 8 | 1.6365876680135958 | 2.450483665840999 | 0.15031172964269102 | 0 | 0 |

São os coeficientes `coefficients` do ajuste final sobre 51, preservados integralmente acima; `calibration_coefficients` no mesmo JSON corresponde ao ajuste anterior e não deve substituí-los. Não há termo cruzado xᵢU. O total S inclui qᵢ: variar um setpoint mantendo os outros sete constantes altera simultaneamente xᵢ e U.

O alvo ajustado pelo código é:

\[
 y_i=\max\{0,q_i-\bar r_i^{OPM}\},\qquad
 \bar r_i^{OPM}=\frac{1}{3600}\sum_{k=1}^{120}(t_k-t_{k-1})WWIR_i(t_k).
\]

A média usa a quadratura histórica com valores no fim de cada intervalo de relatório; não é a vazão no último instante. Os mínimos quadrados não restringem a predição bruta a valores não negativos. Assim, dᵢ<0 é uma propriedade da aproximação empírica, sem interpretação de “déficit físico negativo”. A análise física conserva qᵢ−r̄ᵢ assinado para tornar visível o arredondamento numérico.

## 2. PWL/SOS2 e clipping

No benchmark, x₃² e U² são substituídos pelas interpolantes públicas Lₓ(x₃) e Lᵤ(U):

\[
 d_3^{PWL}=a_3+b_3x_3+c_3U+e_3L_x(x_3)+f_3L_U(U).
\]

Para os outros sete injetores, dᵢᴾᵂᴸ=dᵢ. Há 10 nós para x₃² em [-1,025;3,0125] e 23 para U² em [-8,95;1,8]. Os valores e todos os nós são lidos diretamente do JSON público pelo código reprodutível; não foram regenerados nem ajustados. Z², com Z=(Σr−600)/20, tem 25 nós e pertence à segunda camada de FOPT, não ao déficit. FWIT é afim em Z.

Para nós consecutivos tₖ,tₖ₊₁, a interpolação é:

\[
 L(v)=v_k+\frac{v-t_k}{t_{k+1}-t_k}(v_{k+1}-v_k).
\]

A representação SOS2 impõe λₖ≥0, Σλₖ=1, v=Σtₖλₖ e L(v)=Σvₖλₖ, com no máximo dois pesos consecutivos não nulos. A referência usa binários de segmento para impor a adjacência. Ela representa exatamente o grafo PWL especificado, com aproximação apenas em relação aos quadrados contínuos. Não é permitida extrapolação além dos nós públicos. Todos os argumentos da primeira camada dos 51 casos e das políticas aqui avaliadas estão dentro desses nós.

O erro máximo teórico de interpolar v² em cada intervalo é h²/4. A especificação registra limites de 0,050312982253 para x₃² e 0,059691373967 para U². Eles são limites de componentes; o efeito combinado em d₃ é limitado pela soma desses valores ponderados por |e₃| e |f₃|. Na amostra existente, o máximo |dᴾᵂᴸ−d| é 0,010020128 Sm³/d na calibração, 0,007557135 nas políticas N0/N1 e 0,007410921 em N2. Esses máximos amostrais não são novos limites globais de erro físico.

Depois da regressão, aplica-se:

\[
 c_i=\operatorname{clip}(d_i,0,q_i)=\min(q_i,\max(0,d_i)),\quad r_i=q_i-c_i.
\]

No MILP usa-se dᵢᴾᵂᴸ nessa relação. Explicitamente:

\[
 r_i=\begin{cases}q_i,&d_i\leq0,\\q_i-d_i,&0<d_i<q_i,\\0,&d_i\geq q_i.\end{cases}
\]

A disjunção com seleção binária representa o clipping de forma exata. Os limites `deficit_bounds` e `realized_bounds` servem para constantes Big-M e não devem ser impostos como restrições adicionais. O clipping garante 0≤rᵢ≤qᵢ, não uma pressão. A variável rᵢ é **realizada prevista pelo modelo**, enquanto r̄ᵢᴼᴾᴹ é a realizada observada na simulação.

### Contagem dos três regimes

Para uma contagem exclusiva, d=0 é atribuído ao regime baixo e d=q ao alto. Os limiares permitem r idêntico em regimes adjacentes; não se deve interpretar o binário no limiar como mudança física. Aqui não há d=q.

| Conjunto | Pares | d<0 | d=0 | Baixo d≤0 | Intermediário 0<d<q | Alto d≥q |
|---|---:|---:|---:|---:|---:|---:|
| Calibração 51 | 408 | 67 | 153 | 220 | 188 | 0 |
| P1–P5 N0/N1 | 40 | 10 | 15 | 25 | 15 | 0 |
| P1–P5 N2 | 40 | 10 | 15 | 25 | 15 | 0 |

As contagens literais coincidem no modelo contínuo e no PWL; as magnitudes de d₃ diferem ligeiramente. Em N0/N1, uma das 10 predições estritamente negativas é P5/INJECT6, d≈−1,22×10⁻¹⁵ Sm³/d: trata-se de zero numérico. Com tolerância de 10⁻¹⁰ Sm³/d são 9 negativas e 16 zeros numéricos (N2: 10 e 15; calibração: 67 e 153). O regime baixo permanece 25 nas políticas. Ver `precisao_deficit.csv`. Os zeros estruturais são INJECT2/4/5. Nenhum déficit bruto supera qᵢ: máximo bruto nos 51 = 5,889185 Sm³/d; mínimo = −1,317906. Nas políticas, mínimo = −4,140991, máximo N0/N1 = 5,889185 e N2 = 5,713442. O ramo alto também não é alcançável no domínio público se considerados os limites conservadores vigentes: todos os limites superiores de dᵢ são menores que 6, enquanto os menores qᵢ são pelo menos 34,5 Sm³/d.

`regimes_clipping.csv` discrimina por injetor/modelo; `dados_poco_cenario.csv` permite recuperar cada ocorrência. A contagem de 188 predições positivas não equivale aos 150 déficits observados: o modelo empírico tem erros e pode estimar redução onde a simulação entrega o setpoint.

## 3. Relação observada com WBHP

Os decks usados prescrevem injeção por RATE com pressão limite 420 BARSA. O WBHP não é entrada dos regressores, variável do MILP nem restrição explícita de seu conjunto viável. Sua presença nos dados decorre das simulações que originaram o alvo de déficit.

Para descrever a associação, usa-se Δᵢ=qᵢ−r̄ᵢᴼᴾᴹ>10⁻⁴ Sm³/d como déficit significativo e máximo WBHP≥419,9 bar como proximidade ao limite, conforme os critérios operacionais das extrações históricas. São critérios de tabulação, sem alteração de aceitação do estudo.

| Conjunto | Pares | Δ>10⁻⁴ | Máximo ≥419,9 | Ambos | Δ positivo sem proximidade | Proximidade sem Δ positivo |
|---|---:|---:|---:|---:|---:|---:|
| Calibração 51 | 408 | 150 | 158 | 150 | 0 | 8 |
| N0/N1 P1–P5 | 40 | 11 | 11 | 11 | 0 | 0 |
| N2 P1–P5 | 40 | 11 | 11 | 11 | 0 | 0 |

Todos os 150 pares de calibração com déficit significativo têm máximo de WBHP igual a 420 dentro de tolerância 10⁻⁶ bar; os oito adicionais são apenas próximos. Nas políticas os 11 pares de cada família também atingem 420. P1 não tem déficit significativo; P2 tem em INJECT8; P3 em INJECT7/8; P4 em INJECT1/6/7/8 (N0/N1) ou INJECT1/3/7/8 (N2); P5 em INJECT1/3/7/8 nas duas famílias. Ver `PARECER_DARCY.md` e tabelas físicas.

**Fato documentado:** redução média de entrega e pressão máxima a 420 coexistem nos mesmos pares poço–cenário. **Inferência compatível:** a regressão aprende parte da redução de entrega sob a configuração operacional simulada, incluindo efeitos associados ao limite de pressão. **Relação causal não demonstrada:** os agregados não separam contribuição exclusiva do WBHP, outras interações do reservatório ou duração/controle ativo em cada instante. Não foi realizado contrafactual com outro limite de pressão.

A função de déficit não equivale a uma restrição hidráulica implícita e o clipping não funciona como corte de pressão. Um exemplo esclarecedor é P1: o modelo prevê déficit de aproximadamente 1,592164 Sm³/d em INJECT3, enquanto a simulação entrega 59,5 Sm³/d nesse poço, sem atingir o limite de pressão. O déficit previsto não diagnostica, por si, controle ativo por WBHP.

Nas médias realizadas por poço, MAE/RMSE são 0,228025/0,435488 Sm³/d no ajuste51, 0,600608/1,508800 nas políticas N0/N1 e 0,464968/1,215382 em N2. São descrições, não comparação estatística de superioridade entre formulações; P1/P2 N2 reutilizam resultados físicos de N0/N1, sem replicação independente. O maior erro absoluto por poço é 6,094842 Sm³/d em N0/N1 e 5,912345 em N2.

O resíduo assinado observado mínimo é de ordem 10⁻⁶ Sm³/d, compatível com arredondamento do summary, e não representa entrega excessiva física significativa. `associacao_WBHP.csv` inclui sensibilidade numérica às tolerâncias 10⁻⁶ e 10⁻⁴. Não foram calculados testes inferenciais tratando os 408 pares como independentes.

## 4. Cobertura empírica e extrapolação

| Injetor | q solicitado mín.–máx. | r̄ observado OPM mín.–máx. |
|---|---:|---:|
| 1 | 79,5–79,5 | 76,810352–79,5 |
| 2 | 34,5–79,5 | 34,5–79,5 |
| 3 | 59,5–139,5 | 59,5–137,623356 |
| 4 | 34,5–79,5 | 34,5–79,5 |
| 5 | 34,5–79,5 | 34,5–79,5 |
| 6 | 59,5–118,35 | 59,5–114,655210 |
| 7 | 59,5–139,5 | 59,5–132,233508 |
| 8 | 59,5–112,5 | 59,5–107,177216 |
| Total | 556–636 | 556–632,276864 |

Todas as vazões nesta tabela são Sm³/d. Intervalos realizados são das médias temporais, não de vazões instantâneas ou finais. Intervalos individuais e total não formam uma caixa integralmente amostrada.

| Família | Política | Σq | Σr previsto PWL | Σr̄ observado OPM |
|---|---|---:|---:|---:|
| N0/N1 | P1 | 421,592164 | 420,000000 | 421,592163 |
| N0/N1 | P2 | 485,484404 | 480,000000 | 484,483598 |
| N0/N1 | P3 | 549,628436 | 540,000000 | 540,733721 |
| N0/N1 | P4 | 617,587180 | 600,000000 | 596,471245 |
| N0/N1 | P5 | 636,000000 | 621,275818 | 613,920920 |
| N2 | P1 | 421,592164 | 420,000000 | 421,592163 |
| N2 | P2 | 485,484404 | 480,000000 | 484,483598 |
| N2 | P3 | 549,126890 | 540,000000 | 541,420425 |
| N2 | P4 | 612,616184 | 600,000000 | 597,303288 |
| N2 | P5 | 636,000000 | 622,927673 | 616,733219 |

P1–P3 estão abaixo da faixa total solicitada do ajuste. Seus totais realizados previstos **e observados** também estão abaixo da respectiva faixa observada no ajuste. Não é correto inferir ausência de extrapolação apenas porque os setpoints respeitam os domínios públicos.

Extrapolação nas **entradas solicitadas individuais**: N0/N1 P4/P5 usam q₇=147, superando o máximo calibrado 139,5 em 7,5 Sm³/d; N2/P5 também usa q₇=147 e q₃=140,25, este 0,75 acima do máximo calibrado. N2/P4 está dentro dos intervalos marginais de q e de r, mas isso não resolve a cobertura conjunta.

Extrapolação nas **realizadas**: N0/N1 P1–P3 e N2 P1/P2 têm r₃ previsto abaixo de 59,5; P2/P3 nas duas famílias têm r₈ previsto e observado acima de 107,177216. N0/N1 P4/P5 e N2/P5 têm r₇ previsto e observado acima de 132,233508; N2/P5 tem também r₃ previsto acima de 137,623356. Essas comparações de saída não devem ser confundidas com extrapolação nas entradas da primeira camada. A tabela completa `extrapolacao.csv` inclui valores dentro e fora, separadamente para q, r previsto e r̄ OPM; tolerância descritiva 10⁻⁶ Sm³/d.

**Cobertura conjunta:** todos os vetores de referência estão fora do fecho convexo dos 51 vetores solicitados. Há um certificado direto, além da checagem geométrica por pesos não negativos: nos 51, min(q₂+q₄)=89; em todas as políticas q₂+q₄=69. Qualquer combinação convexa dos 51 mantém q₂+q₄≥89. Portanto nem N2/P4 constitui interpolação multivariada dos setpoints amostrados. Isso caracteriza cobertura global do vetor de entrada; não implica que cada regressor individual, que usa menos variáveis, extrapole em todas as suas próprias coordenadas.

O domínio matemático público admite Σq entre 421 e 636, mais amplo que os totais amostrados. Estar dentro dos nós PWL significa avaliar o grafo sem extrapolação **da interpolante**, mas não estabelece validade empírica do modelo de reservatório nessa região. As simulações de políticas existentes acrescentam verificações pontuais posteriores, sem certificar todo esse domínio e sem constituir ótimo físico global.

## 5. Figuras, condições e recomendação editorial

As quatro figuras têm largura de 7,1 polegadas, textos de 8–9 pt, cores distinguíveis e exportação vetorial SVG e PNG a 300 dpi. Foram inspecionadas visualmente. Pontos coincidentes não recebem deslocamento artificial; símbolos sobrepostos podem representar múltiplos pares, conforme os números das tabelas.

| Arquivo em `figuras/` | Conteúdo e condições | Destinação recomendada |
|---|---|---|
| `fig01_clipping` | Corte d₁ versus Σq com q₁=79,5; corte d₃ versus q₃ com Σq=600. Curvas contínuas reais, clipping e PWL, sem dados sintéticos. | Suplemento metodológico; opcional no corpo se a equação exigir apoio visual. |
| `fig02_solicitada_realizada` | Solicitação/entrega OPM e predições das políticas; painel de déficits previstos/observados inclui os 51. Predição contínua nos 51, PWL nas políticas. Linha tracejada é identidade. | Suplemento: detalha fidelidade e erros ocultos pela escala das vazões. |
| `fig03_deficit_WBHP` | Déficit médio observado versus WBHP máximo, linha 420 e proximidade 419,9; exposição em dias apenas nos 51, diretamente tabulada. | Corpo: responde ao comentário de WBHP com evidência e limites. |
| `fig04_dominio` | Totais solicitados/realizados e faixas individuais solicitadas, com P1–P5 N0/N1 e N2. Cinza representa faixas marginais do ajuste. | Corpo: torna visível a extrapolação e diferencia entrada/saída. |

Legenda proposta Fig.1: “Déficit bruto e após clipping em cortes das funções ajustadas. (a) q₁=79,5 Sm³/d, total solicitado de 421 a 636; cinza indica totais inferiores ao mínimo do ajuste 556. (b) total solicitado 600 Sm³/d, q₃ de 59,5 a 140,25. O total permanece constante neste painel, exigindo compensação nos demais setpoints; não se mantêm os outros sete poços fixos. As funções dependem apenas das coordenadas declaradas, sem escolha de vetor adicional. Curvas são avaliações dos coeficientes e nós reais; não são novos cenários OPM. O trecho q₃>139,5 também excede o máximo individual amostrado. Modelos de INJECT2/4/5 são identicamente nulos e os demais coeficientes constam da tabela.”

Os cortes analíticos não supõem pressão constante nem estimam WBHP. Existem alocações admissíveis dos demais setpoints para os totais declarados; nenhum vetor novo é apresentado como política otimizada ou resultado simulado.

Legenda proposta Fig.3: “Associação descritiva entre déficit médio de injeção e pressão de fundo nos resultados existentes do OPM Flow. Cada ponto resume um par poço–cenário no horizonte de 3.600 dias. (a) máximo de WBHP, com limite420 bar absoluto; pontos em419,9 ou acima são classificados como próximos. (b) tempo reportado próximo ao limite nos 51 cenários. As medidas agregadas não identificam o modo de controle em cada instante nem demonstram causalidade exclusiva. N2/P1/P2 reutilizam as simulações anteriores.”

Legenda proposta Fig.4: “Cobertura dos 51 cenários e posição das políticas de referência. (a) total solicitado versus soma das médias realizadas, comparando modelo PWL e OPM; sombreado cinza delimita separadamente faixas marginais solicitada e realizada. Linhas entre políticas são guias visuais, não soluções intermediárias validadas. (b) faixas individuais solicitadas da calibração em cinza; triângulos N0/N1 e quadrados N2, com cores por política. Coincidências e sobreposições são esperadas. As faixas não representam o fecho convexo: todas as políticas estão fora dele.”

Recomendação científica: priorizar **Fig.4 e Fig.3**, nessa ordem se houver limitação severa de espaço. Fig.4 explicita a limitação de generalização; Fig.3 sustenta a interpretação indireta do déficit. Se apenas uma figura adicional couber, usar Fig.4 e transportar a contingência WBHP ao texto. A inclusão de N2 no corpo depende de seu escopo na versão corrente; se o artigo tratar somente o P2v3, manter N2 no suplemento, sem misturar seus resultados com N0/N1.

## 6. Limitações e decisões reservadas

- Os51 sustentam ajuste e desenvolvimento, não teste independente da primeira camada; E3 foi reutilizado no ajuste final.
- O resultado de associação usa médias, máximos e exposição reportada; não foi feita junção temporal de déficit e controle ativo por passo. Essa evidência temporal não é reivindicada como resultado.
- Não se identifica quanto mudaria a injeção ao alterar420 bar; nenhum contrafactual foi criado.
- Sobreposição marginal, permanência nos nós PWL e validação pontual têm significados diferentes; nenhum deles garante generalização global.
- P1/P2 físicos N2 são reutilizados. Não somar os grupos como replicações independentes.
- Para a camada1, utiliza-se Σmédias WWIR, não FWIT/3600. Por exemplo, N2/P4 tem597,303288 contra597,184097 Sm³/d; diferença de quadratura dos resumos. Nenhum artefato foi corrigido para eliminar essa diferença.
- Nenhuma recomendação altera a formulação ou incorpora WBHP ao MILP. Inclusão de texto/figuras, terminologia e escopo N2 permanecem decisões de Henrique.

## Reprodutibilidade e entregas

Executar da raiz, com Python e dependências numpy, scipy e matplotlib:

```bash
python3 -m venv --system-site-packages /tmp/revisao-deficit-venv
/tmp/revisao-deficit-venv/bin/pip install -r 07_Artigo_Codex/REVISAO_DEFICIT_WBHP_20261130/requirements.txt
/tmp/revisao-deficit-venv/bin/python 07_Artigo_Codex/REVISAO_DEFICIT_WBHP_20261130/analisar.py
/tmp/revisao-deficit-venv/bin/python 07_Artigo_Codex/REVISAO_DEFICIT_WBHP_20261130/analise_darcy.py
```

Os scripts escrevem exclusivamente nesta pasta; não importam executores do estudo. `linprog` em `analisar.py` verifica apenas pertinência geométrica ao fecho convexo, sem resolver novamente o benchmark ou gerar políticas. Os CSVs contêm 488 linhas analíticas:408 da calibração,40 N0/N1 e40 N2; são indexações, não488 simulações independentes. `near_days` fica vazio para políticas, evitando converter contagem de amostras em duração sem conferir os tempos.

- `RESULTADOS_CALCULADOS.md`: tabulação completa gerada automaticamente.
- `dados_poco_cenario.csv`, `regimes_clipping.csv`, `dominio_calibracao.csv`, `politicas_totais.csv`, `extrapolacao.csv`, `geometria_conjunta.csv`, `certificado_geometrico.json`, `precisao_deficit.csv`, `associacao_WBHP.csv`: dados e cálculos auditáveis.
- `PROPOSTA_REVISAO_E_RESPOSTAS.md`: textos candidatos para 4.2/4.3 e resposta ao revisor.
- `PARECER_GAUSS.md`, `PARECER_DARCY.md`, `PARECER_NEWTON.md`: conferências especializadas.
- `MANIFESTO_FONTES.json`: fontes da análise principal, hashes e ambiente; `DARCY_RESUMO.json`/`DARCY_DADOS_FISICOS.csv`: conferência física independente.
