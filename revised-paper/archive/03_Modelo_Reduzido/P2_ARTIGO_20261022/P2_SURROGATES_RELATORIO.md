# Seleção dos surrogates P2 — calibração antes do E2

**Treino:** 52 casos (13 Etapa 1 + 27 Etapa 2 calibração/adaptativos + 12 P2-E1).
C037–C044 e P2-E2 não participam desta seleção.

|Resposta|Família|p|rank|RMSE LOO|MAE LOO|máx. abs. LOO|R² LOO|drift coef.|
|---|---|---:|---:|---:|---:|---:|---:|---:|
|FOPT|linear_7d|8|8|487.033|354.356|1733.902|0.94935|0.0650|
|FOPT|quadratico_7d **← selecionado**|15|15|182.067|133.763|528.954|0.99292|0.0425|
|FOPT|hibrido_L_PWL79|12|12|195.360|159.061|490.448|0.99185|0.0479|
|FOPT|hibrido_Q_PWL79|15|15|224.968|165.967|770.979|0.98919|0.0639|
|FWIT|linear_7d|8|8|5155.682|3685.951|19633.839|0.99400|0.0167|
|FWIT|quadratico_7d **← selecionado**|15|15|1994.346|1303.575|6017.247|0.99910|0.0110|
|FWIT|hibrido_L_PWL79|12|12|2526.554|1930.829|6776.268|0.99856|0.0117|
|FWIT|hibrido_Q_PWL79|15|15|2762.692|1966.906|8037.419|0.99828|0.0178|

Seleção congelada em P2_SURROGATES_CONGELADOS.json antes de qualquer execução/leitura de P2-E2.
Este script não resolve o MILP P2 e não executa OPM.
