# Formulação MILP exata do problema público P2

Fonte de todos os dados: `shared/problema_p2_public.json`. Para cada `--epsilon`, maximiza-se `FOPT` sujeito a `FWIT ≤ epsilon_FWIT`. A implementação usa `scipy.optimize.milp` (HiGHS). O horizonte de 3600 dias é metadado público; as funções de saída já estão expressas na escala fornecida e não são multiplicadas pelo horizonte.

## Variáveis e conjunto viável

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. (q_1=79.5); os demais (q_i) pertencem exatamente aos intervalos `decision_variables.domains`. A única restrição coletiva ordinária é \(\sum_i q_i\le636\). Defina

\[
 Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,
 \quad Z=(\sum_ir_i-600)/20,\quad u_i=(r_i-80)/20.
\]

O déficit (d_i) é exatamente a soma dos termos em `layer1_deficit_models`: intercepto, coeficientes de (o_i,Q) e, para INJECT3, coeficientes dos valores interpolados `own2_INJECT3` e `Q2`. Campos ausentes têm coeficiente zero. A relação pública é

\[r_i=q_i-\operatorname{clip}(d_i,0,q_i).\]

Os limites auxiliares públicos de déficit provam que, em todo o domínio, (d_i<q_i) nos cinco poços com déficit não nulo: os maiores limites superiores são, respectivamente, 2.2434, 3.8416, 5.5830, 5.1449 e 5.8893, menores que os menores (q_i) correspondentes. Portanto `clip(d_i,0,q_i)=max(0,d_i)` em todo o conjunto viável original. Esta identidade elimina apenas um ramo matematicamente impossível. Para os três modelos vazios, (d_i=0) e (r_i=q_i).

Para cada déficit não trivial, introduza (c_i=\max(0,d_i)) e binária (a_i). Se (L_i,U_i) são os limites auxiliares de déficit fornecidos, expandidos em (10^{-7}) para fora por arredondamento decimal, a codificação é

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i a_i,
\quad c_i\le d_i-L_i(1-a_i),\quad r_i=q_i-c_i.
\]

Esses Big-M são válidos para todo ponto original. `deficit_bounds` e `realized_bounds` não são adicionados como restrições independentes. `realized_bounds` servem apenas para conferir a cobertura inferior da tabela `Z2`; os limites superiores de (r_i) decorrem de (r_i\le q_i) e da capacidade. WBHP é somente validação externa e não entra no MILP.

## Interpolação linear exata

Para cada tabela pública `own2_INJECT3`, `Q2` e `Z2`, sejam os nós (x_j), valores (v_j) e segmentos (j=0,\ldots,n-2). Introduza uma binária (b_j) e distância contínua (t_j) para cada segmento:

\[
 \sum_jb_j=1,\quad 0\le t_j\le(x_{j+1}-x_j)b_j,
 \quad x=\sum_j(x_jb_j+t_j),
 \quad y=\sum_j\left(v_jb_j+\frac{v_{j+1}-v_j}{x_{j+1}-x_j}t_j\right).
\]

Assim (y) pertence exatamente ao gráfico interpolado, inclusive nos nós; nenhum valor é extrapolado. Os extremos das tabelas cobrem os argumentos viáveis: `own2_INJECT3` cobre todo o domínio de (o_3), `Q2` cobre (Q\in[-8.95,1.8]), e `Z2` cobre o limite inferior auxiliar de (Z\approx-10.0850890062015) até (1.8). A diferença subpicométrica entre a soma dos limites decimais de `realized_bounds` e o primeiro nó é arredondamento dos dados; ela não é imposta como restrição, e o ponto extremo simultâneo desses limites não precisa ser viável.

## Saídas e objetivo

Se (g(Z)) é a interpolação pública `Z2`, as igualdades do segundo nível são

\[
FOPT=501555.5938340376+\sum_{i=1}^8\beta_i u_i-167.73716538798362\,g(Z),
\]
\[
FWIT=2159936.0100392425+71980.73309472566\,Z.
\]

Os oito \(\beta_i\) são lidos diretamente de `layer2.FOPT.coefficients`. O MILP maximiza a variável `FOPT` e impõe somente `FWIT ≤ --epsilon` além das relações e domínios públicos. `R` é \(\sum_i r_i\). `solver_gap` é o limite relativo certificado pelo solucionador. Se existir `experimental_extension`, a implementação acrescenta exatamente as restrições públicas de regime, cardinalidade e capacidade de grupo e devolve as binárias em `regimes`.

## Rastreabilidade

`solve.py` lê o JSON público em cada execução. `Builder.pwl` codifica as três tabelas sem funções quadráticas; `build_and_solve` codifica domínios, capacidade, déficits, clip, saídas, epsilon e eventual extensão. `B/[PROVENANCE_MASKED].py` calcula diretamente as funções públicas no ponto retornado e foi executado antes e depois da implementação; os resultados estão preservados em `evidence.json`.
