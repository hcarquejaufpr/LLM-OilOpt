# Formulação MILP exata do problema P2 público

Fonte única: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). O programa `solve.py` lê essa fonte em cada execução. `model.json` contém a matriz esparsa expandida para o valor de `epsilon_FWIT` da política P1; para outro valor, use `--model`.

## Variáveis e conjunto viável

Para cada poço $i$, $q_i$ é a vazão solicitada e $r_i$ a realizada. Impõem-se somente $q_1=79.5$, os intervalos públicos de $q_2,\ldots,q_8$, $\sum_i q_i\le636$, $FWIT\le\epsilon_{FWIT}$, e as igualdades que definem os recursos e as funções do arquivo público. Em particular, `deficit_bounds` e `realized_bounds` **não** são restrições sobre $d_i$ ou $r_i$; WBHP também não é restrição.

Defina

\[
Q=(\sum_iq_i-600)/20,\quad o_3=(q_3-80)/20,\quad
Z=(\sum_ir_i-600)/20.
\]

Cada déficit $d_i$ segue exatamente `layer1_deficit_models`. As entradas `own2` e `Q2` de INJECT3 são valores **interpolados linearmente** nos nós públicos de `own2_INJECT3` e `Q2`. Coeficientes ausentes são zero. Para os poços de déficit identicamente zero, $r_i=q_i$.

Para $i\in\{1,3,6,7,8\}$, sejam $L_i,U_i$ os `deficit_bounds` fornecidos. Eles servem somente como constantes válidas de Big-M. Como $U_i<\min q_i$ para cada um desses poços, a identidade pública

\[
r_i=q_i-\operatorname{clip}(d_i,0,q_i)
\]

é exatamente $r_i=q_i-t_i$, $t_i=\max(d_i,0)$. O grafo de $t_i$ é imposto com $b_i\in\{0,1\}$:

\[
t_i\ge0,\quad t_i\ge d_i,\quad
t_i\le d_i-L_i(1-b_i),\quad t_i\le U_i b_i.
\]

Logo $b_i=1$ seleciona o déficit positivo, $b_i=0$ o déficit não positivo; em $d_i=0$, ambos são equivalentes. A saída `regimes` registra esses binários e usa zero para poços cujo déficit é identicamente zero.

## Grafos de interpolação

Para cada uma das três funções públicas $f\in\{\mathrm{own2\_INJECT3},Q2,Z2\}$, com nós $x_0<\cdots<x_n$ e valores $y_j$, são introduzidos $\lambda_j\ge0$ e $s_k\in\{0,1\}$ para os segmentos $k=0,\ldots,n-1$:

\[
\sum_j\lambda_j=1,\quad \sum_ks_k=1,\quad
x=\sum_jx_j\lambda_j,\quad f(x)=\sum_jy_j\lambda_j,
\]
\[
\lambda_0\le s_0,\quad \lambda_n\le s_{n-1},\quad
\lambda_j\le s_{j-1}+s_j\quad(1\le j<n).
\]

Assim apenas dois nós adjacentes podem receber peso, inclusive nos nós de transição. A função usada é a interpolação linear publicada, sem extrapolação e sem substituição por parábolas. A faixa de `Q2` contém todo $Q$ viável: o mínimo solicitado é 421, que dá $Q=-8.95$, e a capacidade dá $Q\le1.8$. A faixa de `Z2` contém o $Z$ viável; em particular $r_i\le q_i$ dá $Z\le1.8$, e a minimização auxiliar de $Z$ sobre as demais relações do modelo deu $-9.030124665830405$, acima do primeiro nó $-10.085089006201$. Essa verificação auxiliar não é uma restrição do modelo entregue.

## Objetivo e execução

As equações da segunda camada são

\[
FOPT=\beta_0+\sum_{i=1}^8\beta_i(r_i-80)/20+\beta_{Z2}\,\operatorname{PWL}_{Z2}(Z),
\quad FWIT=\gamma_0+\gamma_Z Z,
\]

com todos os coeficientes lidos diretamente do JSON público. O MILP maximiza $FOPT$ impondo $FWIT\le\epsilon_{FWIT}$. Na interface do SciPy/HiGHS, a função minimizada é $-FOPT$.

Execute, por exemplo:

```bash
python3 solve.py --epsilon 1512109.412187 --output resultado.json
```

`--model caminho.json` exporta a matriz do MILP para o epsilon escolhido. A saída contém `status`, `epsilon_FWIT`, mapas `requested` e `realized`, $R=\sum_i r_i$, `FOPT`, `FWIT`, `solver_gap` e `regimes`. Quando não há solução, os campos de solução são `null`.
