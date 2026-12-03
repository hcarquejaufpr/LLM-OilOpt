# P2-E3 — identificação de derating e injeção realizada

Data: 22/10/2026.

## Motivo

O teste reservado P2-E2 mostrou degradação concentrada nos casos com carga total alta.

- P2R01–P2R03, Qtotal=606: erros pequenos.
- P2R04–P2R08, Qtotal=636: superestimação sistemática de FOPT e FWIT.
- O erro acompanha fortemente o déficit entre injeção solicitada e realizada, associado a WBHP/derating.

Conclusão de trabalho: antes de acrescentar interações q_i q_j ao surrogate de produção, deve-se modelar explicitamente a passagem:

requested q -> realized q -> FOPT/FWIT.

P2-E2 permanece apenas como evidência diagnóstica e não entra em refit.

## Objetivo do P2-E3

Identificar o comportamento de derating em políticas combinadas próximas da capacidade e avaliar se surrogates construídos com variáveis realizadas explicam melhor FOPT/FWIT.

## Campanha física

Congelar 12 novos casos, todos distintos de E2:

- 4 casos em Qtotal=620;
- 4 casos em Qtotal=628;
- 4 casos em Qtotal=636.

Todos:
- INJECT1=79,5;
- q2/q4/q5 dentro de [34,5;79,5];
- q3/q6/q7/q8 dentro do domínio físico já explorado;
- combinações deliberadamente diferentes entre doadores e receptores;
- sem usar resultados E2 para ajustar os valores após execução.

A matriz congelada está em `MATRIZ_P2_E3_DERATING.csv`.

## Respostas a extrair

Além de FOPT e FWIT, registrar obrigatoriamente:

- q_i requested;
- q_i realized_mean;
- q_i realized_final;
- WBHP_max por poço;
- tempo em WBHP >= 419,9 bar;
- déficit volumétrico por poço;
- déficit total;
- soma requested;
- soma realized_mean.

## Modelagem após E3

Avaliar duas camadas separadas:

1. surrogate de realização/derating:
   requested q -> realized_mean q;
2. surrogate físico:
   realized_mean q -> FOPT/FWIT.

Somente se resíduos relevantes permanecerem após essa decomposição, testar interações quadráticas.

## Validação

E2 não volta a ser teste cego.

Após escolher/congelar a nova arquitetura com dados de calibração + E3, criar um novo conjunto reservado P2-E4.

Não executar A×B antes de aprovação no E4.

## Leitura dos gráficos de correlação

### Heatmap no nível de caso

O primeiro gráfico resume as correlações entre as variáveis agregadas de cada uma das 12 simulações P2-E3.

Ele mostra como se relacionam:

- a vazão total solicitada (`Qtotal_requested`);
- a vazão total média efetivamente realizada (`Qtotal_realized_mean`);
- a diferença entre solicitado e realizado (`Qtotal_gap_mean`);
- o déficit volumétrico total causado por derating;
- FOPT, FWIT e FWPT.

A leitura principal é que o aumento da solicitação total não se converte integralmente em aumento da injeção realizada. À medida que o sistema se aproxima das limitações de WBHP, crescem o gap e o déficit volumétrico.

FWIT e FWPT acompanham muito mais diretamente a injeção efetivamente realizada do que apenas os setpoints solicitados, reforçando a necessidade de separar a etapa hidráulica da etapa de resposta do reservatório.

### Heatmap no nível de poço

O segundo gráfico reúne todas as observações poço × caso e relaciona:

- vazão solicitada;
- vazão média realizada;
- vazão final realizada;
- WBHP máximo;
- tempo próximo ao limite de 420 bar;
- número de passos com derating;
- déficit volumétrico.

O objetivo é evidenciar que o derating não ocorre de forma uniforme entre os injetores.

INJECT2, INJECT4 e INJECT5 praticamente reproduzem os setpoints solicitados, enquanto INJECT1, INJECT3, INJECT6, INJECT7 e INJECT8 apresentam limitação por pressão em diferentes intensidades.

INJECT6 e INJECT8 concentram os maiores déficits nos casos de maior carregamento, indicando que a previsão da vazão realizada deve considerar o estado simultâneo dos demais injetores e não apenas o setpoint individual.

Os dois gráficos são usados como evidência exploratória para justificar a arquitetura em duas camadas; não constituem, isoladamente, teste estatístico confirmatório.

## Mapas de correlação — resultados

### Nível de caso

![[figures/P2_E3_CORRELACAO_CASOS.svg]]

### Nível de poço

![[figures/P2_E3_CORRELACAO_POCOS.svg]]

## Mapas de correlação — registro de análise

A partir dos 12 casos P2-E3, deverão ser gerados dois heatmaps diagnósticos.

### Heatmap 1 — nível de caso

Variáveis:
- Qtotal_requested;
- Qtotal_realized_mean;
- Qtotal_gap_mean;
- deficit_volume_total_m3;
- FOPT_final;
- FWIT_final;
- FWPT_final.

Objetivo: visualizar a relação entre solicitação total, realização física, déficit por derating e respostas acumuladas.

Interpretação esperada: destacar que requested e realized deixam de ser equivalentes quando o sistema entra em limitação por WBHP.

### Heatmap 2 — nível de poço

Variáveis:
- requested;
- realized_mean;
- realized_final;
- WBHP_max;
- time_ge419_9_days;
- derating_steps;
- deficit_volume_m3.

Objetivo: identificar quais poços concentram o derating e a proximidade do limite de WBHP.

A análise preliminar do E3 indica maior impacto em INJECT6 e INJECT8, com INJECT2/4/5 praticamente sem derating.

### Uso científico

Os heatmaps serão tratados como análise exploratória/diagnóstica. Com n=12 casos, não devem ser usados isoladamente como evidência estatística confirmatória.

## Próximo passo

Avançar para a modelagem em duas camadas:

1. requested q -> realized_mean q;
2. realized_mean q -> FOPT/FWIT.

Somente após avaliar os resíduos dessa arquitetura decidir se termos de interação entre poços são necessários.

P2-E2 permanece fora de qualquer refit e P2-E4 será o próximo conjunto reservado.

## Arquitetura em duas camadas — preparada em 22/10/2026

A modelagem foi organizada para separar explicitamente a limitação hidráulica da resposta do reservatório.

### Camada 1 — requested → realized_mean

Objetivo:

[
q^{req} 
ightarrow widehat{q}^{real}
]

Base de desenvolvimento:
- 27 casos da Etapa 2 com papel CALIBRACAO/ADAPTATIVO;
- 12 casos P2-E1;
- total de calibração: 39 casos;
- 12 casos P2-E3 usados como validação de desenvolvimento;
- após seleção da família, reajuste em 51 casos antes do futuro P2-E4.

P2-E2 e C037–C044 são explicitamente proibidos no ajuste.

Para cada poço, a variável modelada é o déficit:

[
d_i=q_i^{req}-q_i^{real}
]

e:

[
widehat q_i^{real}=q_i^{req}-widehat d_i
]

Famílias candidatas:
- déficit zero;
- linear em carga total;
- linear em setpoint próprio + carga total;
- quadrático aditivo em setpoint próprio + carga total;
- linear multivariável com os setpoints solicitados.

Regra de seleção:
1. comparar RMSE na validação de desenvolvimento E3;
2. se duas famílias estiverem dentro de 5%, preferir a mais simples;
3. usar LOO na calibração como verificação adicional;
4. somente depois reajustar a família escolhida nos 51 casos.

Arquivo de execução:
`03_Modelo_Reduzido/P2_ARTIGO_20261022/camada1_derating.py`.

### Camada 2 — realized_mean → FOPT/FWIT

Objetivo:

[
widehat q^{real} 
ightarrow widehat{FOPT},widehat{FWIT}
]

Famílias candidatas:
- linear 8D;
- linear 8D + termo quadrático da vazão total realizada;
- quadrático aditivo 8D.

A avaliação terá duas leituras:

**Oracle:** usa `realized_mean` observado no OPM. Mede se separar a física hidráulica resolve o problema estrutural.

**End-to-end:** usa `realized_mean` previsto pela Camada 1. Mede o desempenho real da arquitetura que poderá entrar no otimizador.

O resultado será comparado ao surrogate direto anterior:

[
q^{req}
ightarrow FOPT/FWIT
]

Arquivo de execução:
`03_Modelo_Reduzido/P2_ARTIGO_20261022/camada2_reservoir.py`.

### Critério para avançar

A arquitetura em duas camadas só deverá ser congelada se o desempenho end-to-end no E3 melhorar materialmente o surrogate direto anterior e permanecer fisicamente coerente.

Depois disso:
1. congelar Camada 1 + Camada 2;
2. criar um novo conjunto reservado P2-E4;
3. validar sem refit;
4. somente após aprovação no E4 retomar o benchmark de otimização e o A×B.

O P2-E2 permanece como diagnóstico histórico e não será reutilizado como teste cego nem como dado de ajuste.

## Visão simplificada do P2

### O que estamos tentando construir

O objetivo do P2 é criar um modelo reduzido suficientemente fiel para ser usado por um otimizador e depois validado novamente no OPM Flow.

Fluxo geral:

[
	ext{OPM Flow}

ightarrow
	ext{modelo reduzido}

ightarrow
	ext{MILP/MIQP}

ightarrow
	ext{validação física no OPM}
]

Neste momento, o trabalho está no bloco **modelo reduzido**.

### Por que o modelo anterior precisou ser revisto

O surrogate anterior assumia diretamente:

[
q^{req}
ightarrow FOPT,FWIT
]

Entretanto, o P2-E2 mostrou que, em cenários com maior carga, a vazão solicitada não é necessariamente a vazão efetivamente injetada.

A causa observada é a limitação por WBHP, que provoca redução da vazão efetiva de alguns injetores.

Portanto:

[
q^{req}
eq q^{real}
]

em parte relevante do domínio de operação.

### Nova representação

A arquitetura foi separada em duas etapas físicas.

#### Camada 1 — comportamento hidráulico dos injetores

[
q^{req}
ightarrow widehat q^{real}
]

Pergunta respondida:

> Se o otimizador solicitar determinada vazão a cada poço, quanto efetivamente será injetado considerando as limitações hidráulicas?

O P2-E3 confirmou que INJECT2, INJECT4 e INJECT5 praticamente reproduzem os setpoints, enquanto INJECT1, INJECT3, INJECT6, INJECT7 e INJECT8 apresentam derating em diferentes intensidades.

#### Camada 2 — resposta do reservatório

[
widehat q^{real}
ightarrow widehat{FOPT},widehat{FWIT}
]

Pergunta respondida:

> Dada a injeção que efetivamente chega ao reservatório, qual é a resposta esperada em óleo acumulado e água injetada acumulada?

### Resultado atual

Na validação de desenvolvimento P2-E3, a arquitetura em duas etapas melhorou substancialmente o surrogate direto anterior.

**FOPT**
- surrogate direto anterior: RMSE ≈ 692 m³;
- arquitetura em duas camadas: RMSE ≈ 223 m³;
- redução aproximada do erro: 68%.

**FWIT**
- surrogate direto anterior: RMSE ≈ 7.782 m³;
- arquitetura revisada em duas camadas: RMSE ≈ 902 m³;
- redução aproximada do erro: 88%.

Para FWIT, foi mais eficiente prever diretamente a vazão total realizada:

[
Q_{total}^{req}
ightarrow widehat Q_{total}^{real}
ightarrow widehat{FWIT}
]

enquanto FOPT continua utilizando a distribuição de vazões realizadas por poço.

### Onde estamos

A arquitetura atual é **candidata**, mas ainda não é considerada validada.

O P2-E3 foi usado como validação de desenvolvimento e, portanto, não pode funcionar como teste cego final.

### Próximo passo

1. revisar os resíduos e erros caso a caso da arquitetura atual;
2. confirmar que não há comportamento físico inadequado ou erro concentrado em algum cenário;
3. congelar a arquitetura Camada 1 + Camada 2;
4. criar um novo conjunto reservado P2-E4;
5. executar P2-E4 no OPM sem reajustar o modelo;
6. somente se o P2-E4 for aprovado, voltar à formulação MILP/MIQP e ao futuro experimento A × B.

Resumo:

[
oxed{q^{req}}

ightarrow
oxed{	ext{limitações hidráulicas}}

ightarrow
oxed{q^{real}}

ightarrow
oxed{FOPT/FWIT}
]

Este é o estado atual do modelo reduzido P2.
