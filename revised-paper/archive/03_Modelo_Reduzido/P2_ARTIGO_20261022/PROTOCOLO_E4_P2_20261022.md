# Protocolo E4 — validação independente da arquitetura P2

**Data de preparação:** 2026-10-22
**Status:** protocolo preparado e congelado documentalmente; E4 não executado nesta rodada.
**Arquitetura:** `requested -> realized -> FOPT/FWIT`.

## 1. Finalidade

E4 é a validação independente da cadeia contínua e das políticas produzidas pela futura formulação PWL/SOS2/MILP. E4 não pode ser usado para selecionar família, ajustar coeficientes, refazer fit, escolher nós, escolher `epsilon` após observar resultados ou alterar a arquitetura.

## 2. Casos congelados

O conjunto reservado de E4 é:

`P2R01, P2R02, P2R03, P2R04, P2R05, P2R06, P2R07, P2R08`.

Esses casos são os oito casos P2-E2 reservados e não entram em calibração, desenvolvimento E3, seleção de família ou refit. `C037-C044` permanecem reservados fora do E4 e não devem ser usados nesta validação.

A matriz, os setpoints solicitados, os hashes e os outputs OPM devem permanecer selados para qualquer decisão de tuning. A existência de artefatos históricos de simulação não autoriza reabrir, ajustar ou substituir o protocolo.

## 3. Independência

Antes de abrir qualquer resultado E4, deve ser verificado:

- nenhum `P2R01-P2R08` aparece nos 39 casos de calibração;
- nenhum caso E4 aparece nos 12 casos E3;
- nenhum caso E4 foi usado na seleção de família, refit de 51 casos, escolha de malha, `big-M` ou `epsilon`;
- os coeficientes, equações, domínios, nós, tolerâncias e grade de `epsilon` estão hashados antes da leitura dos resultados;
- não há refit, ajuste manual ou seleção posterior com base em qualquer métrica E4.

## 4. Execuções e comparações

Para cada política avaliada, registrar sem alterar o setpoint:

1. `q_requested` da política;
2. `r_realized` observado no OPM e `r_realized_hat` previsto pela Camada 1;
3. `R=sum(realized)` observado e previsto;
4. FOPT OPM, FOPT contínuo previsto e FOPT PWL/MILP previsto;
5. FWIT OPM, FWIT contínuo previsto e FWIT PWL/MILP previsto;
6. WBHP observado como validação física externa;
7. status de domínio, clip, finitude e violações.

A política base, as políticas correspondentes à grade de `epsilon` e qualquer política adicional devem ser definidas antes da abertura dos resultados E4.

## 5. Separação dos erros

Reportar três camadas sem somá-las por conveniência:

### 5.1 OPM × surrogate contínuo

Para cada resposta `Y`:

`e_continuo = Y_OPM - Y_surrogate_continuo`

Avaliar FOPT e FWIT com MAE, RMSE, máximo absoluto, viés e erro relativo quando o denominador for adequado.

### 5.2 Surrogate contínuo × PWL

`e_PWL = Y_surrogate_continuo - Y_surrogate_PWL`

Este erro é calculado no mesmo vetor `realized`, sem simulação OPM. Reportar também o limite analítico da malha e o máximo observado nos nós/intervalos.

### 5.3 Política otimizada × OPM

`e_politica = Y_OPM(policy) - Y_MILP_PWL(policy)`

O valor da política deve ser comparado também com a previsão contínua para distinguir erro de representação de erro físico. Nenhuma diferença será chamada de ganho físico sem a comparação OPM correspondente.

## 6. Métricas

Para FOPT e FWIT, por política e agregado E4:

- MAE;
- RMSE;
- máximo absoluto;
- viés médio;
- erro relativo quando definido;
- preservação da ordenação entre políticas, quando aplicável;
- violações de `FWIT <= epsilon` e da capacidade solicitada;
- distância entre `R` previsto e observado;
- WBHP e demais verificações físicas externas.

## 7. Critérios quantitativos de aceitação propostos

Os critérios são pré-especificados para avaliação, não para tuning:

| Item | Critério de aceitação E4 |
|---|---|
| Domínio/clip | 100% das políticas e poços com `0 <= realized <= requested`, tolerância `1e-8 Sm3/d` |
| Extrapolação | 0 ocorrências; todas as entradas ficam nos domínios congelados e todos os argumentos PWL nos nós/extremos |
| Coerência de R | `abs(R - sum(realized)) <= 1e-8 Sm3/d` no modelo e `<= 1e-6 Sm3/d` na exportação numérica |
| Camada contínua FOPT | RMSE E4 `<= 2.000 Sm3` e máximo absoluto `<= 5.000 Sm3` |
| Camada contínua FWIT | RMSE E4 `<= 12.000 m3` e máximo absoluto `<= 30.000 m3` |
| PWL FOPT | erro absoluto contínuo-PWL `<= 15 Sm3` por política |
| PWL FWIT | erro absoluto contínuo-PWL `<= 1.000 m3` por política |
| Política final | política MILP-PWL deve ser comparada no OPM; nenhum critério de sucesso será declarado sem essa execução |
| WBHP | 0 violações do limite externo de 420 bar, ou classificação explícita de inviabilidade física |

Os limiares FOPT/FWIT são critérios de aceitação propostos para o protocolo e não resultados observados. Caso algum critério seja excedido, o resultado é `não aceito para validação`, sem refit ou tuning dentro do E4.

## 8. Tratamento de WBHP

WBHP = 420 bar permanece uma validação física externa. Não é restrição do MILP, não participa da seleção do surrogate e não pode ser usado para alterar a formulação durante E4.

## 9. Regra de encerramento

Após abrir os resultados, apenas a classificação contra os critérios congelados é permitida. Qualquer mudança de família, coeficiente, domínio, malha, `big-M`, `epsilon`, arquitetura ou protocolo exige uma nova rodada metodológica separada, sem retroagir sobre este E4.

## 10. Proibição operacional desta rodada

Este arquivo prepara e congela o protocolo. Nesta rodada não são executados OPM, novas simulações, solver, E4, refit, seleção de família ou experimento LLM.
