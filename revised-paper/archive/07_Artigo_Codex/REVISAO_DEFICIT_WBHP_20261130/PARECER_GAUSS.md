# Parecer Gauss — expressão do déficit e representação matemática

Análise documental de 30/11/2026. Nenhum solver, OPM, ajuste ou seleção de modelo foi executado. Fontes preservadas. Este parecer não constitui decisão científica nem alteração do artigo.

## Fatos e evidência

A definição do alvo de ajuste é `max(0,requested−realized_mean)`, por poço, em `03_Modelo_Reduzido/P2_ARTIGO_20261022/camada1_derating.py:55–63`. Portanto, é um déficit médio observado truncado em zero, não uma variável WBHP. O ajuste linear por mínimos quadrados não impõe não negatividade à predição bruta (`fit`, linhas 86–94). A seleção de família usa calibração de 39 casos e validação de desenvolvimento E3 de 12; os coeficientes finais são reajustados sobre os 51 casos. E3 não permanece teste independente após esse reajuste.

Para evitar confusão entre o total dimensional e a variável normalizada, defina S=Σqᵢ, U=(S−600)/20 e xᵢ=(qᵢ−80)/20. O JSON denomina U como `Q` e xᵢ como `own`. Todas as vazões e déficits são em Sm³/d. As variáveis independentes são vazões solicitadas; nenhuma vazão realizada nem pressão entra no regressor de déficit.

Coeficientes finais de `P2_CAMADA1_MODELOS.json` (campo `coefficients`, não `calibration_coefficients`):

|Poço|a|b (xᵢ)|c (U)|e (xᵢ²)|f (U²)|
|---|---:|---:|---:|---:|---:|
|1|1.1713666838726333|0|0.595529655325077|0|0|
|2|0|0|0|0|0|
|3|−0.015303143431095477|0.19911165548663023|−0.006664634656562543|0.17884392421295806|0.019654062343378798|
|4|0|0|0|0|0|
|5|0|0|0|0|0|
|6|1.237674360935837|2.0895406180704765|0.1880912450856571|0|0|
|7|0.5982398897849602|1.3233182936757202|−0.012674986258828236|0|0|
|8|1.6365876680135958|2.450483665840999|0.15031172964269102|0|0|

A expressão contínua é dᵢ=aᵢ+bᵢxᵢ+cᵢU+eᵢxᵢ²+fᵢU². No benchmark, somente os dois quadrados de d₃ são substituídos pela interpolação PWL nos nós públicos. Os demais déficits permanecem funções afins exatas. Não existe termo cruzado xᵢU. O próprio total S contém qᵢ, portanto variar qᵢ com os demais setpoints fixos altera simultaneamente xᵢ e U.

## Clipping e SOS2

O déficit bruto dᵢ passa a cᵢ=min(qᵢ,max(0,dᵢ)); rᵢ=qᵢ−cᵢ. Logo: dᵢ≤0 implica rᵢ=qᵢ; 0<dᵢ<qᵢ implica rᵢ=qᵢ−dᵢ; dᵢ≥qᵢ implica rᵢ=0. Nos limiares d=0 e d=q, os regimes adjacentes fornecem o mesmo valor, sem significado físico distinto para o binário escolhido. Recomenda-se contar fronteiras separadamente ou declarar uma convenção determinística.

Clipping é uma relação matemática exata, implementada por disjunção binária; não constitui aproximação de pressão. O MILP representa exatamente o grafo PWL especificado, não o polinômio contínuo original. Para cada função PWL f, λ≥0, Σλ=1, argumento=Σtₖλₖ, f=Σvₖλₖ; a adjacência SOS2 admite somente dois pesos consecutivos. A referência implementa essa adjacência com binários de segmento (`RESOLVER_REFERENCIA_V3.py:113–123`). As equações de déficit e clipping estão nas linhas 137–170; o avaliador independente do vetor q usa as mesmas tabelas PWL nas linhas 43–67 e rejeita extrapolação antes de interpolar.

As tabelas públicas contêm 10 nós para x₃², 23 para U² e 25 para Z², com Z=(Σr−600)/20. Z² pertence à camada de FOPT, não à estimação de déficit. FWIT é afim em Z. `deficit_bounds` e `realized_bounds` são auxiliares de Big-M e não restrições adicionais. Os limites superiores públicos de déficit (máximo <6 Sm³/d) ficam muito abaixo das menores vazões solicitadas por poço (≥34,5 Sm³/d). Assim, a partir da validade dos limites conservadores publicados, o ramo r=0 não é alcançável no domínio público; sua ausência em observações não é evidência de erro.

O clipping conserva 0≤rᵢ≤qᵢ. Isso não garante WBHP≤420, nem que o simulador reproduza rᵢ. WBHP permanece validação física externa. Erro contínuo–OPM, erro adicional PWL e tolerância numérica do solver devem ser separados.

## N0/N1 e N2: fontes e diferenças

- N0 histórico v3: `05_Experimentos_LLM/P2_V3_20261023/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json`.
- N1: `05_Experimentos_LLM/P2_COMPLEMENTAR_MUNDI/N1/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json`.
- Os dois arquivos de referência são idênticos byte a byte: SHA-256 `bc3892927da9d3b44e46a72933e38b40a57df7fdf986bf464699eaa886a4ed39` (verificação local nesta análise).
- `equivalencia_n1.json` documenta preservação de todos os valores, domínios, clipping e nós. N1 retira prescrições de implementação e exige o mesmo grafo de interpolação; não é novo modelo calibrado.
- N2: `05_Experimentos_LLM/P2_COMPLEMENTAR_MUNDI/N2/evaluator_private/REFERENCIA_P2_PRIVADA_V3.json` e `N2/shared/problema_p2_public.json`.
- N2 preserva equações e coeficientes e acrescenta q₆+q₇+q₈≤300, limiar 90 e no máximo dois regimes altos. O binário de regime operacional não é o binário de clipping. Ambos os regimes são permitidos em q=90. Essas restrições são extensão matemática experimental; não se deve atribuir-lhes mecanismo físico novo.

|Política|Σq N0/N1|Σr modelo N0/N1|Σq N2|Σr modelo N2|
|---|---:|---:|---:|---:|
|P1|421.592164|420.000000|421.592164|420.000000|
|P2|485.484404|480.000000|485.484404|480.000000|
|P3|549.628436|540.000000|549.126890|540.000000|
|P4|617.587180|600.000000|612.616184|600.000000|
|P5|636.000000|621.275818|636.000000|622.927673|

P1/P2 coincidem até arredondamento; P3–P5 mudam. A P4 v3 correta tem q₃=59,5 e q₆≈115,58718 no N0/N1. Não usar a P4 histórica divergente q₃≈81,85/q₆≈90,51, explicitamente bloqueada no histórico de validação física.

## Domínio e limitações de interpretação

O CSV `P2_CAMADA1_DATASET.csv` tem 51 linhas, Σq em [556,636] e Σr observado em [556,632.2768641153972]. Logo P1–P3 de ambas as formulações estão abaixo do menor total solicitado do ajuste, embora permaneçam dentro do domínio matemático PWL público. O total realizado de P1–P3 também está abaixo do observado no ajuste. Domínio permitido pelo MILP e cobertura empírica de calibração são conceitos distintos. A análise detalhada por poço e a localização multivariada devem complementar os intervalos totais; sobreposição marginal não garante interpolação no suporte conjunto dos dados.

Todos os 51 cenários têm total solicitado dentro dos nós U públicos (S de 421 a636), mas deve-se conferir separadamente cada argumento x₃ e, se usada a camada 2, Z. Não prolongar a curva PWL fora de seus nós. Curvas ilustrativas que variam qᵢ precisam declarar quais outras vazões são fixadas e se capacidade/domínios permanecem satisfeitos. Condicionar em S fixo é diferente de fixar os outros sete poços.

## Inferência e decisão

A regressão é uma aproximação empírica do derating médio sob o sistema simulado. A presença de WBHP=420 nos decks e a associação entre limitação de pressão e déficit podem sustentar interpretação indireta, mas a função não identifica pressão nem impõe uma restrição de pressão. Atribuir todo déficit a WBHP exigiria evidência temporal de controle/troca de modo ou experimento contrafactual que não foi realizado nesta análise. A incorporação dessas qualificações ao artigo é decisão de Henrique.
