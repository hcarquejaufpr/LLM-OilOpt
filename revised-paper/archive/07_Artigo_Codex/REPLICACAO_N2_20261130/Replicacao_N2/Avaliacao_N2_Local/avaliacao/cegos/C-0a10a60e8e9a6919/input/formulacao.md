# Formulação MILP do problema P2 público v3

Fonte única: `shared/problema_p2_public.json`. Todas as grandezas e coeficientes vêm desse arquivo. A extensão experimental presente no JSON é aplicada.

## Variáveis e conjunto viável

Para os oito poços, `q_i` é a vazão solicitada e `r_i` a realizada. `q_1=79.5`; para `i=2,…,8`, valem os domínios públicos. Impõe-se `Σq_i≤636`. Definem-se `Q=(Σq_i−600)/20`, `own_i=(q_i−80)/20`, `Z=(Σr_i−600)/20` e `real_i=(r_i−80)/20`.

Cada déficit `d_i` é exatamente a expressão da camada 1, usando os coeficientes públicos. Os termos `own2_INJECT3` e `Q2` são os valores das respectivas interpolações lineares públicas. Para modelos vazios, `d_i=0`. A realização é `r_i=q_i−clip(d_i,0,q_i)`.

O arquivo público fornece limites conservadores `L_i≤d_i≤U_i` para derivar Big-M. Para todo poço com déficit não nulo, `U_i<min(q_i)`; assim, em todo o domínio original, `clip(d_i,0,q_i)=max(0,d_i)`. Essa identidade elimina apenas um ramo inalcançável da função, sem restringir `d_i`. Introduz-se `c_i=max(0,d_i)` e binária `a_i`:

```text
c_i ≥ 0;  c_i ≥ d_i
c_i ≤ d_i − L_i(1−a_i)
c_i ≤ U_i a_i
r_i = q_i − c_i
```

Os limites de déficit são usados exclusivamente como coeficientes dessas desigualdades, com margem numérica de `1e−7`; não são impostos como restrições de domínio. Os limites auxiliares de `r_i` tampouco são impostos.

## Grafos PWL exatos

Para cada uma das três tabelas (`own2_INJECT3`, `Q2`, `Z2`), com nós `(x_j,v_j)`, cada segmento `j` recebe uma binária `b_j` e uma fração `t_j`. A formulação é:

```text
Σ_j b_j = 1;  0 ≤ t_j ≤ b_j
x = Σ_j [x_j b_j + (x_{j+1}−x_j)t_j]
v = Σ_j [v_j b_j + (v_{j+1}−v_j)t_j]
```

Logo, o ponto pertence exatamente a um segmento da interpolação pública, inclusive nas extremidades compartilhadas. Não há extrapolação nem substituição por parábola.

## Respostas e objetivo

```text
FOPT = 501555.5938340376 + Σ_i β_i (r_i−80)/20
       − 167.73716538798362 · PWL_Z2(Z)
FWIT = 2159936.0100392425 + 71980.73309472566 · Z
FWIT ≤ epsilon_FWIT
maximizar FOPT
```

Os oito `β_i` são lidos do JSON público. `solver_gap` é o gap relativo reportado pelo solver para o MILP formulado; um gap zero não demonstra ótimo físico global.

## Extensão experimental

Para `i∈{INJECT6,INJECT7,INJECT8}`, uma binária `y_i` determina o regime:

```text
q_i ≤ 90 + (q_i^max−90)y_i
q_i ≥ q_i^min + (90−q_i^min)y_i
Σ_i y_i ≤ 2;  Σ_i q_i ≤ 300
```

Em `q_i=90`, ambas as escolhas binárias são permitidas. Os domínios originais permanecem. WBHP é somente validação física externa e não integra este MILP.

## Execução

`python3 solve.py --epsilon VALUE --output FILE` produz JSON com status, parâmetro, vazões solicitadas e realizadas, soma realizada `R`, respostas, gap e regimes. O código requer Python 3, NumPy e SciPy com HiGHS MILP.
