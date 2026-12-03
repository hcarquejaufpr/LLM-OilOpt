# Formulação MILP do problema público P2 v3

Fonte única dos dados: `shared/problema_p2_public.json`. O script lê esse arquivo em cada execução. A extensão experimental presente nele está ativa; portanto, os resultados desta implementação pertencem ao conjunto viável experimental. Não se usa OPM, referência privada ou WBHP.

## Variáveis e conjunto viável

Para os oito poços, `q_i` é a taxa solicitada e `r_i` a taxa realizada modelada. `q_1=79,5`; os demais `q_i` respeitam exatamente os intervalos de `decision_variables.domains`. Impõe-se `Σq_i≤636`. Definem-se `Q=(Σq_i−600)/20`, `own_3=(q_3−80)/20`, `R=Σr_i` e `Z=(R−600)/20` por igualdades.

Para `i=6,7,8`, a extensão experimental usa `y_i∈{0,1}` e `T=90`:

```
q_i ≤ T + (q_i^max−T)y_i
q_i ≥ q_i^min + (T−q_i^min)y_i
Σ_{i=6}^8 y_i ≤ 2
q_6+q_7+q_8 ≤ 300
```

Assim, `y_i=0` admite `q_i≤90`, `y_i=1` admite `q_i≥90`, e ambos admitem igualdade. Os domínios originais continuam válidos. Essas são restrições matemáticas experimentais públicas, sem interpretação física nova.

## Interpolação linear exata

Cada uma das três funções públicas `own2_INJECT3`, `Q2` e `Z2` é representada por seus nós `(x_k,v_k)`, pesos `λ_k≥0` e indicadores de segmento `s_j∈{0,1}`:

```
Σ_k λ_k = 1;  Σ_j s_j = 1
x = Σ_k x_k λ_k;  f(x) = Σ_k v_k λ_k
λ_k ≤ s_{k−1}+s_k
```

Indicadores inexistentes nas extremidades valem zero. Apenas os dois nós de um segmento escolhido podem receber peso; nos nós compartilhados, qualquer segmento adjacente é válido. Logo, esta é a **igualdade do gráfico interpolado**, inclusive para valores de tabela arredondados. O domínio dos nós impede extrapolação. Não há substituição por funções quadráticas.

## Déficits e clipping

`d_i` é a expressão afim de `layer1_deficit_models` em `Q`, `own_i` e, para o poço 3, os valores interpolados `own2_INJECT3` e `Q2`. Modelos vazios dão `d_i=0`. Para realizar `u_i=max(d_i,0)`, usa-se binário `b_i`, com limites auxiliares válidos `L_i,U_i` obtidos de `deficit_bounds` com margem numérica de `10⁻⁶`:

```
u_i ≥ d_i;  u_i ≥ 0
u_i ≤ d_i − L_i(1−b_i)
u_i ≤ max(U_i,0)b_i
```

Para `c_i=min(u_i,q_i)`, usa-se binário `t_i`, `M_i^a=max(0,U_i−q_i^min)` e `M_i^b=q_i^max`:

```
c_i ≤ u_i;  c_i ≤ q_i
c_i ≥ u_i − M_i^a(1−t_i)
c_i ≥ q_i − M_i^b t_i
r_i = q_i−c_i
```

Consequentemente, `r_i=q_i−clip(d_i,0,q_i)` exatamente. `deficit_bounds` serve apenas para calcular Big-M; `realized_bounds` não é imposto. Não há limites de variável adicionais para `d_i` ou `r_i`.

## Objetivo, parâmetro e retorno

`FOPT` e `FWIT` são igualdades com os coeficientes de `layer2` e `Z2` interpolado. O programa maximiza `FOPT` sujeito a `FWIT≤epsilon_FWIT`. `--epsilon VALUE` fornece o parâmetro, e `--output FILE` recebe JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, nesta especificação, `regimes`. As métricas de saída são recalculadas diretamente pelas funções públicas no ponto retornado e comparadas às variáveis do MILP; divergência causa erro. `solver_gap` é o gap relativo reportado pelo HiGHS via SciPy. Ele certifica apenas o MILP formulado.

Erros de entrada, inviabilidade ou falha do solver terminam com código não zero; não são convertidos em soluções. Não se executa simulação física.
