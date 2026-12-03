# Diagnóstico da calibração — decisão mínima

Responsável: Gauss/Bernoulli. Auditoria somente de leitura, sem regressão nova, sem solver e sem execução Flow. Não houve mudança de modelo ou de método.

## Conclusão

**Não há correção demonstrada do confundimento que preserve simultaneamente o proxy atual, os quatro injetores fixos em 79.5, os papéis independentes de calibração/validação e a proibição de gerar dados.** Os dados existentes permitem diagnosticar e tornar transparente a limitação. Não permitem declarar que ela foi resolvida.

## Evidência quantitativa

| Universo verificado | Casos completos | Fixos INJECT1/2/4/5=79.5 | Observação |
|---|---:|---:|---|
| Dataset FOPT atual | 122 | 1 | Apenas `manual17/s00_base`; os outros 121 variam ao menos um injetor omitido |
| Base WBHP 3.600 dias | 666 | 1 confirmado na tabela + 1 recuperado por schedule | 664 com oito vazões solicitadas documentadas; 2 originalmente sem esses campos |
| Ótimo + P1/P2/P3 | 4 | 4 | Reservados à validação física/robustez; não são calibração independente |

A base WBHP contém 536 cenários `egg-ml2-broad-search`, 50 `egg-night-01`, 31 `egg-refined-01`, 24 `egg-final-probe`, 17 `egg-manual-17`, 6 `egg-ml1-validation` e 2 `resultados`. Dos 664 casos com oito vazões conhecidas, somente `egg-manual-17/s00_base` tem os quatro fixos em 79.5. Os dois sem vazão na tabela foram conferidos nos schedules originais:

- `resultados/egg-baseline`: oito vazões 79.5; FOPT=502965.625, T=3600; repete o vetor e o valor do caso base já conhecido.
- `resultados/egg-scenario-01`: INJECT1=99.5 e INJECT2=59.5; não satisfaz o conjunto fixo.

Fontes desses dois schedules e sumários: `${OPM_ROOT}/backup_snapshot/resultados/egg-baseline/` e `egg-scenario-01/`. Os SMSPEC existentes foram lidos por `opm.io.ecl.ESmry`, sem executar o simulador.

A pasta antiga `OPM_NOVAS_SIMULACOES/MILP_CANDIDATA_001/` tem o mesmo vetor e FOPT do ótimo Ubuntu; não constitui ponto novo. Cópias em `auditoria/` e `saida_base_preservada/` também não devem ser contadas como novos cenários independentes apenas por terem caminhos distintos.

**Assim, neste escopo inventariado, há cinco vetores distintos completos compatíveis com os quatro fixos:** o base, o ótimo e as três perturbações. Somente um pertence à calibração histórica; os quatro restantes já são evidência de validação/robustez.

## Por que filtrar os dados não resolve sozinho

O proxy PWL atual tem intercepto, quatro coeficientes lineares e quatro coeficientes de dobra: nove coeficientes. Filtrar a calibração existente para manter os fixos deixa apenas um ponto; não identifica a superfície. Mesmo reutilizar os cinco vetores conhecidos deixaria menos observações que coeficientes e consumiria a evidência reservada à validação, além de mudar o protocolo. Não se propõe essa reutilização.

Adicionar as vazões omitidas como explicativas ou mudar os valores fixos pode ser tecnicamente investigado com dados já existentes, mas altera formulação, domínio ou estratégia de ajuste. É decisão metodológica, não limpeza de CSV. Não foi feito.

## Auditoria do consolidado

- Todos os hashes do manifesto conferiram; nenhuma divergência de fonte.
- 122 IDs únicos; 119 vetores únicos. Três pares repetidos ficam somente na calibração; não foi encontrado mesmo vetor de oito vazões atravessando calibração/teste.
- Split hash original preservado: 97/25. Hinge mediano reproduzido [100,93.75,99.5,91.125]. Não houve ajuste novo.
- Contagens 4 casos × 8 poços; vazões solicitadas coincidem entre tabela de cenários e tabela de poços; T=3600, capacidade=636, domínio retangular respeitado.
- MAE de teste reproduzido; erros por ponto usam a respectiva predição PWL, mantendo a previsão constante antiga em campo separado.
- O script só escreve em sua própria pasta. O manifesto cobre insumos numéricos lidos, não todos os scripts explicativos do projeto. Leituras físicas dependem do Python de sistema com `opm.io.ecl`.
- As verificações de contagens, papéis, hashes anteriores/atuais, declaração METRIC nos decks, domínio, capacidade, erros, MAE e coerência entre tabelas foram incorporadas como asserts persistentes no consolidador. Mudanças nas fontes já manifestadas interrompem a reprodução com indicação do arquivo; novas fontes entram no manifesto somente após as verificações. A saída de execução fica em `verificacao_execucao.log`. O manifesto é local, não uma assinatura externa de autenticidade.

## Decisão de Henrique — duas opções

**Pergunta:** qual papel científico o proxy atual deve ter antes do experimento A × B?

**Opção A — referência exploratória provisória:** manter todos os arquivos e parâmetros atuais, explicitar confundimento e limitar as conclusões a execução/correção perante a referência provisória e aos quatro pontos físicos observados. Pode avançar a preparação técnica, sem chamar a referência de benchmark físico final validado.

**Opção B — referência final condicionada à revisão da calibração:** não congelar benchmark nem iniciar comparação conclusiva até Henrique aprovar como obter calibração compatível com os fixos ou revisar a formulação. Os dados inventariados não demonstram resolução só por filtragem; qualquer reformulação, novo ajuste ou plano futuro de simulação deve ser aprovado separadamente. Não há execução OPM autorizada nesta rodada.

**Recomendação técnica:** B para claims de validade física final; A permite continuar somente os preparativos e verificações exploratórias. Escolher A não remove a limitação; escolher B adia o congelamento, mas evita usar a fidelidade local de quatro pontos como garantia da superfície inteira. Nenhuma das opções foi escolhida em nome de Henrique.
