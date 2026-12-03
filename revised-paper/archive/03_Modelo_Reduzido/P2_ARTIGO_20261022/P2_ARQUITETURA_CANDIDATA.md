# P2 — Arquitetura candidata antes do E4

**Status:** arquitetura de desenvolvimento; ainda não validada em E4.

## Princípio metodológico
O RMSE será usado como **métrica de avaliação**, não como mecanismo para gerar novas hipóteses.

Novas famílias de modelo só devem ser consideradas quando houver justificativa física ou metodológica clara.

## Arquitetura candidata

### FOPT
Manter a arquitetura de duas camadas já avaliada:

```
requested por poço -> realized_mean por poço -> FOPT
```

Motivo:
- FOPT depende da distribuição espacial da injeção entre os poços;
- a simplificação baseada apenas em vazão total piorou o desempenho;
- o modelo anterior apresentou melhora clara sobre o surrogate direto no E3.

### FWIT
Usar a relação física:

```
requested por poço -> Qtotal_realized previsto -> FWIT
```

Motivo:
- FWIT é praticamente a integral temporal da vazão total realmente injetada;
- o novo modelo de derating total apresentou RMSE E3 de 1,494 Sm3/d;
- o FWIT end-to-end resultante apresentou RMSE de 5.361 m3,
  melhor que o baseline direto de 7.782 m3.

## O que NÃO fazer
- não testar novas famílias apenas para reduzir RMSE;
- não usar E2/P2R/C037-C044 para ajuste;
- não abrir E4 antes de congelar especificação e critérios;
- não introduzir WBHP como restrição MILP sem decisão explícita;
- não alterar o manuscrito principal automaticamente.

## Próximo gate
Antes de abrir E4:
1. revisar se a arquitetura acima é fisicamente coerente;
2. congelar famílias, variáveis e coeficientes;
3. definir critérios quantitativos de aprovação do E4;
4. registrar hashes/proveniência;
5. somente então executar E4.
