# P2 — diagnóstico de derating total

**Status:** desenvolvimento; sem novas simulações e sem congelamento.

Gate prático para superar o baseline FWIT: RMSE(Qtotal_realized) < **2.162 Sm³/d**.

Melhor candidato de desenvolvimento: **pressure_load_compact**, ridge=1.
RMSE E3: **1.494 Sm³/d**.
MAE E3: **1.342 Sm³/d**.
Viés E3: **+1.289 Sm³/d**.
Gate atingido: **SIM**.

## Regra de decisão
- Se o gate for atingido com comportamento caso a caso coerente: revisar antes de congelar.
- Se o gate não for atingido: não aumentar complexidade indefinidamente; desenhar pequena campanha OPM focada no derating simultâneo.
