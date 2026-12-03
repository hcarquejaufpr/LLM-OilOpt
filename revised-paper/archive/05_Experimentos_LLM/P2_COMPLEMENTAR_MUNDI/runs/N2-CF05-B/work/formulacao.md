# Formulação MILP exata do problema público P2

Fonte única dos dados: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). O parâmetro de cada execução é `epsilon_FWIT`.

## Variáveis e conjunto viável

Para cada poço (i\), (q_i\) é a vazão solicitada e (r_i\) a realizada. (q_1=79.5\); os demais (q_i\) usam exatamente os intervalos públicos. Impõe-se (\sum_i q_i\le636\). Defina

\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
Z=(\sum_i r_i-600)/20,\quad a_i=(r_i-80)/20.
\]

O déficit (d_i\) é o intercepto público mais os termos `own` e `Q` indicados em `layer1_deficit_models`. Para INJECT3 acrescentam-se `own2` vezes a interpolação pública de (o_3\) e `Q2` vezes a interpolação pública de (Q\). Coeficientes ausentes valem zero. A realização é

\[
r_i=q_i-\operatorname{clip}(d_i,0,q_i).
\]

Os limites públicos de déficit garantem (d_i<q_i\) em todos os domínios: o maior limite superior é 5.889184739362, enquanto o menor (q_i\) é 34.5. Logo a expressão de realização é **identicamente** (r_i=q_i-\max(d_i,0)\) em todo o conjunto viável, inclusive nos pontos de fronteira. A implementação usa (c_i=\max(d_i,0)\) e uma binária (b_i\) para cada déficit não nulo. Com (M_i^+=\max(0,\overline d_i)+10^{-6}\) e (M_i^-=\max(0,-\underline d_i)+10^{-6}\):

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le M_i^+ b_i,\quad
c_i\le d_i+M_i^-(1-b_i),\quad r_i=q_i-c_i.
\]

Os limites `deficit_bounds` servem somente para obter esses (M\) válidos e provar a equivalência da função de clipping. `realized_bounds` não são impostos. Nenhuma condição WBHP é incluída.

## Interpolação linear exata

Para cada função pública (f\) (`own2_INJECT3`, `Q2`, `Z2`), seja ((x_j,v_j)\) a sequência de nós e valores. Para cada intervalo (j\), há uma binária (s_j\) e uma fração (t_j\):

\[
\sum_j s_j=1,\quad 0\le t_j\le s_j,\quad
x=\sum_j[x_js_j+(x_{j+1}-x_j)t_j],\quad
f(x)=\sum_j[v_js_j+(v_{j+1}-v_j)t_j].
\]

Assim, exatamente um segmento é escolhido e o valor é interpolado linearmente entre seus nós. Segmentos vizinhos podem representar o mesmo nó; não há extrapolação. Os números em `nodes` e `values` são usados diretamente, sem substituí-los por quadráticas.

## Objetivo e parâmetro

\[
FOPT=501555.5938340376+\sum_{i=1}^{8}\beta_i a_i
-167.73716538798362\,\operatorname{PWL}_{Z2}(Z),
\]

onde (\beta_i\) são os oito coeficientes públicos `r1` a `r8`. Maximiza-se (FOPT\). O outro resultado é

\[
FWIT=2159936.0100392425+71980.73309472566 Z,
\qquad FWIT\le\epsilon_{FWIT}.
\]

No arquivo computacional, o objetivo é multiplicado por (-1/1000\) para a interface de minimização, e a restrição FWIT por (1/10^6\). Essas mudanças de escala preservam exatamente a solução matemática.

## Extensão experimental pública

Para (i\in\{6,7,8\}\), a binária (y_i\) indica o regime alto. Com limite de domínio (L_i,U_i\), a implementação impõe

\[
q_i\le90+(U_i-90)y_i,\qquad
q_i\ge L_i+(90-L_i)y_i,\qquad
\sum_{i=6}^8 y_i\le2,\qquad \sum_{i=6}^8q_i\le300.
\]

Ambos os regimes aceitam (q_i=90\). Essas restrições fazem parte da extensão experimental publicada; todas as restrições originais continuam vigentes.

## Interface e artefatos

`python3 solve.py --epsilon VALUE --output FILE` resolve com SciPy/HiGHS e grava os campos pedidos. `solver_gap` é a lacuna relativa reportada pelo solucionador. Em caso de inviabilidade ou ausência de prova de otimalidade, o arquivo informa o estado e usa `null` para valores de solução. `model.json` é a exportação numérica do mesmo MILP para o epsilon P4; `--export-model FILE` exporta qualquer outra instanciação. `evidence.json` liga requisitos, código e verificações.
