# P2 — Especificação PWL/SOS2/MILP da arquitetura congelada

**Status:** especificação gerada e versionada; auditoria determinística estrutural aprovada; ainda não resolvida pelo solver e não validada no OPM.
**Arquitetura:** `requested -> realized -> FOPT/FWIT`.  
**E3:** desenvolvimento. **E4:** concluída como `E4 APROVADO COM RESSALVAS`.

**Protocolo E4:** preparado e congelado documentalmente em
`PROTOCOLO_E4_P2_20261022.md`; resultados formais preservados nos artefatos E4.

## O que foi iniciado

A arquitetura contínua aprovada foi traduzida para uma especificação
PWL/SOS2/MILP em:

`P2_PWL_SOS2_MILP_ESPECIFICACAO.json`

O JSON registra domínios, nós PWL, funções quadráticas aproximadas, termos da
Camada 1, `clip`, limites conservadores de big-M, variáveis SOS2, objetivo,
restrição epsilon e separação dos erros.

O gerador é:

`gerar_pwl_sos2_milp.py`

## Proveniência FWIT

Os coeficientes FWIT usados no ajuste de calibração de 39 casos foram
materializados em:

`P2_FWIT_CALIBRACAO39_MODELO.json`

Eles são distintos dos coeficientes refit-51 usados como referência contínua
para a otimização. O artefato registra separadamente calibração, E3 oracle e
E3 end-to-end. E3 continua sendo desenvolvimento, não teste independente.

## Elementos da formulação

- `INJECT1` permanece fixo em `79,5 Sm3/d`;
- `INJECT2` a `INJECT8` usam os domínios congelados;
- capacidade solicitada: `sum(q_i) <= 636 Sm3/d`;
- a Camada 1 representa o déficit por poço e aplica
  `realized = requested - clip(deficit, 0, requested)`;
- funções quadráticas da Camada 1 e da Camada 2 são aproximadas por PWL;
- pesos adjacentes são representados por SOS2;
- FOPT é maximizado sob `FWIT <= epsilon`;
- WBHP continua validação física externa, não restrição MILP.

## Auditoria técnica fechada nesta rodada

### Domínio analítico de R

O domínio conservador `[0,636]` foi substituído por um intervalo derivado por
aritmética intervalar das equações refit-51 da Camada 1, mantendo a restrição
`R <= Q <= 636`:

- `R_min = 398,298219875970 Sm3/d`;
- `R_max = 636 Sm3/d`;
- `Z=(R-600)/20` em `[-10,0850890062, 1,8]`.

O limite inferior é conservador porque calcula limites por poço sem explorar
correlações entre poços. O limite superior é limitado pela capacidade
solicitada e é coerente com `0 <= realized <= requested`.

### Nós, SOS2 e erro PWL

- `own_INJECT3^2`: 10 nós, passo normalizado máximo `0,4486111111`, erro
  máximo `0,0503129823` em unidades normalizadas ao quadrado;
- `Q^2`: 23 nós, passo normalizado máximo `0,4886363636`, erro máximo
  `0,0596913740`;
- `Z^2`: 25 nós, passo normalizado máximo `0,4957447355`, erro máximo
  `0,0613087416`;
- contribuição máxima isolada do termo `Z^2` para FOPT: aproximadamente
  `10,284 Sm3`.

Os erros são limites de interpolação linear de `x^2`, calculados por `h^2/4`.
O erro da cascata completa continua sendo medido por avaliação determinística
da formulação, sem misturá-lo ao erro OPM-surrogate.

### Auditoria determinística da preparação MILP

O auditor `auditar_pwl_sos2_milp.py` verificou 1.200 pontos admissíveis sem
resolver o MILP, executar OPM ou alterar coeficientes. A auditoria preliminar
aprovou domínio/capacidade, SOS2, grade de `epsilon` e comparação contínuo/PWL.
A auditoria concreta das desigualdades de clip encontrou `big-M` insuficiente
em `INJECT1`, `INJECT6`, `INJECT7` e `INJECT8`; portanto, o gate de resolução
está bloqueado. Os máximos absolutos contínuo menos PWL foram `0,0101710383` para
`realized`, `12,0503311 Sm3` para FOPT e `36,6059395 m3` para FWIT. Esses
valores são diagnóstico da representação determinística e não substituem a
validação de políticas no OPM.

O artefato reprodutível está em
`P2_MILP_AUDITORIA_DETERMINISTICA.json`; o solver permanece
`NOT_ATTEMPTED_BIG_M_AUDIT_FAILED` para as cinco candidatas.

### Clip e big-M

Cada poço usa três regimes mutuamente exclusivos (`low`, `mid`, `high`) e
mantém `realized=requested-clip(deficit,0,requested)`. Os limites de déficit
intervalares e os `big-M` estão materializados no JSON regenerado. A auditoria
usa `max(abs(deficit_min), abs(deficit_max), requested_max, 1)`; esse valor é
válido para todas as desigualdades da disjunção no domínio declarado. Um
aperto regime-específico exige auditoria da codificação concreta do solver.

Para tornar a implementação verificável, defina `c_i=clip(d_i,0,q_i)` e
binários `y_low_i,y_mid_i,y_high_i`:

```text
y_low_i + y_mid_i + y_high_i = 1
0 <= c_i <= q_i

y_low_i = 1  =>  c_i = 0       e d_i <= 0
y_mid_i = 1  =>  c_i = d_i     e 0 <= d_i <= q_i
y_high_i = 1 =>  c_i = q_i     e d_i >= q_i
r_i = q_i - c_i
```

Cada implicação deve ser expandida por big-M usando os limites registrados no
JSON. A igualdade `d_i` usa os termos lineares e os valores PWL das auxiliares
`own_i^2` e `Q^2`; cada auxiliar PWL usa `sum(lambda)=1`,
`x=sum(node*lambda)` e adjacência SOS2. Para `Z^2`, a mesma regra alimenta a
expressão de FOPT; FWIT usa o mesmo `Z` sem criar um segundo total realizado.

### Grade candidata de epsilon

Os candidatos são calculados pelo FWIT contínuo refit-51:

| R alvo (Sm3/d) | epsilon FWIT candidato (m3) |
|---:|---:|
| 420 | 1.512.109,412187 |
| 480 | 1.728.051,611471 |
| 540 | 1.943.993,810755 |
| 600 | 2.159.936,010039 |
| 636 | 2.289.501,329610 |

São candidatos pré-especificados, não resultados de otimização. A restrição é
sempre `FWIT_hat <= epsilon`, com a mesma variável `R` alimentando FOPT e FWIT.

## Separação de erros

O desenvolvimento deve reportar separadamente:

1. erro do modelo contínuo em relação ao OPM;
2. erro adicional da aproximação PWL em relação ao modelo contínuo;
3. erro total entre a política MILP-PWL e o OPM.

O arquivo JSON não contém resultado de solver nem resultado OPM novo.

## Reprodução e manifesto

O manifesto determinístico está em:

`P2_CONGELAMENTO_MANIFESTO.json`

Ele registra SHA-256 dos scripts, modelos, coeficientes FWIT-39 e
especificação PWL/SOS2/MILP, além das versões de Python, NumPy e plataforma.
O manifesto não inclui horário de geração para permanecer reprodutível.

Para reconstruir:

```bash
python3 materializar_fwit_calibracao39.py
python3 gerar_pwl_sos2_milp.py
python3 registrar_p2_congelamento.py
```

Esses comandos não executam OPM, solver, E4 ou LLM.

## Limites

`P2_REPRESENTACAO_MILP_PWL.md` é um documento histórico de uma representação
anterior e não deve ser usado como especificação desta arquitetura sem nova
decisão explícita.

Não reabrir seleção de surrogate ou arquitetura sem novo gate de Henrique.