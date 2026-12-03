# Proposta de expansão do espaço de decisão — 22/10/2026

## Motivação

A análise do domínio admissível vigente mostrou que o MILP-PWL atual escolhe o caso-base e que nenhum cenário OPM já executado dentro desse domínio supera numericamente seu FOPT de **502.965,625 Sm³**.

Entretanto, a exploração histórica ampla contém políticas fisicamente simuladas com desempenho substancialmente maior. O objetivo desta nota é identificar **qual restrição de escopo está impedindo o modelo atual de alcançar essas políticas**, sem executar nova simulação e sem alterar o manuscrito.

## Evidência principal

Melhor histórico completo:

- INJECT1 = 79,5
- INJECT2 = 34,5
- INJECT3 = 99,5
- INJECT4 = 34,5
- INJECT5 = 34,5
- INJECT6 = 124,5
- INJECT7 = 104,5
- INJECT8 = 124,5
- Qtotal solicitado = 636 Sm³/d
- FOPT OPM = **510.793,6875 Sm³**
- FWIT = **2.210.926,75 Sm³**

Comparado ao caso-base:

- ΔFOPT = **+7.828,0625 Sm³** (+1,5564%)
- ΔFWIT = **−61.631,25 Sm³** (−2,7120%)

Esse caso está fora do problema vigente por dois motivos:
1. INJECT2/4/5 não estão fixos em 79,5; estão em 34,5.
2. q6=124,5 e q8=124,5 excedem os limites atuais de 118,35 e 112,5.

## Isolando o efeito de liberar poços fixos

Existe, porém, um cenário histórico que **respeita os limites atuais de q3/q6/q7/q8**, mas reduz INJECT2/4/5:

- caso `q3_119p5_q6_114p5_q7_114p5_q8_104p5`
- INJECT1 = 79,5
- INJECT2 = 34,5
- INJECT4 = 34,5
- INJECT5 = 34,5
- q3 = 119,5
- q6 = 114,5
- q7 = 114,5
- q8 = 104,5
- Qtotal solicitado = 636 Sm³/d
- FOPT OPM = **510.729,1875 Sm³**
- FWIT = **2.217.868,25 Sm³**

Comparado ao caso-base:

- ΔFOPT = **+7.763,5625 Sm³** (+1,5436%)
- ΔFWIT = **−54.689,75 Sm³** (−2,4065%)

Portanto, **a maior parte da oportunidade histórica já aparece sem ultrapassar os limites atuais dos quatro poços livres**. A restrição estrutural mais importante é manter INJECT2/4/5 fixos em 79,5.

## Padrão dos melhores históricos

Nos 100 maiores valores de FOPT histórico completo:

- INJECT1 = 79,5 em 100/100;
- INJECT2 = 34,5 em 100/100;
- INJECT4 = 34,5 em 100/100;
- INJECT5 = 34,5 em 100/100.

Isso é uma evidência empírica forte de que a redistribuição de água para longe de INJECT2/4/5 está associada às melhores políticas **dentro da exploração realizada**.

**Cautela:** esse padrão não prova que 34,5 seja o ótimo físico de INJECT2/4/5. Ele pode refletir a malha/estratégia usada na exploração histórica. O valor deve ser tratado como pista para desenho experimental, não como novo limite ótimo.

## Interpretação

O modelo vigente responde corretamente à pergunta que recebeu:

> Como distribuir água entre INJECT3/6/7/8 mantendo INJECT1/2/4/5 em 79,5?

A exploração histórica sugere que uma pergunta operacionalmente mais valiosa pode ser:

> Como redistribuir a capacidade total entre um conjunto maior de injetores, mantendo a física e os limites operacionais?

Logo, o potencial de ganho não aponta para erro do solver ou falha da LLM. Aponta para **escopo de decisão restrito** no benchmark atual.

## Extensão recomendada para a dissertação

### Etapa E1 — expansão mínima

Manter INJECT1 fixo em 79,5 e promover **INJECT2/4/5** a variáveis de decisão, juntamente com INJECT3/6/7/8.

Motivos:
- os 100 melhores históricos mantêm INJECT1 em 79,5;
- os mesmos 100 reduzem INJECT2/4/5 para 34,5;
- isso permite testar a principal fonte aparente de ganho com expansão controlada de dimensão.

A decisão passaria de 4 para **7 variáveis**.

### Etapa E2 — revisão de limites

Depois de E1, avaliar se os limites de q6 e q8 precisam ser ampliados. O melhor histórico global usa 124,5 em ambos, acima dos limites atuais.

Essa ampliação não deve ser feita automaticamente: os limites precisam ser justificados por dados físicos, malha experimental e comportamento WBHP/derating.

### Etapa E3 — modelo completo

Somente se E1/E2 mostrarem necessidade e houver suporte físico, considerar os **8 injetores como decisões**.

## Consequências metodológicas

A expansão exige um novo modelo reduzido. Não é válido reutilizar diretamente a PWL atual para INJECT2/4/5 porque ela foi calibrada para um problema em que esses poços estavam fixos.

Seriam necessários, em nova fase:
1. definir domínio e limites físicos para INJECT2/4/5;
2. desenhar campanha OPM controlada que varie esses controles;
3. testar efeitos principais e interações;
4. recalibrar/validar PWL ou modelo alternativo;
5. reservar teste externo;
6. somente então formular e resolver o MILP expandido;
7. validar a política resultante no OPM.

## Relação com o estudo LLM

A extensão é especialmente útil para a dissertação porque também aumenta a complexidade do problema matemático.

Ela pode servir para testar **H3**:
> o benefício de SDD/TDD pode aumentar em problemas mais complexos/acoplados.

E pode compor estudos futuros de **H4/H5**, desde que a comparação LLM seja novamente congelada e independente da fase de construção física.

## Recomendação atual

**Não executar OPM ainda.**

Primeiro:
- consolidar esta expansão como hipótese/roadmap;
- revisar os dados históricos de INJECT2/4/5 e seus limites observados;
- identificar quais níveis já foram simulados e onde existem lacunas;
- só então propor uma matriz mínima de novos casos para aprovação de Henrique.

A próxima atividade recomendada é, portanto, **mapear a cobertura histórica de INJECT2/4/5 e estimar qual campanha adicional mínima seria necessária para uma extensão de 7 variáveis**.
