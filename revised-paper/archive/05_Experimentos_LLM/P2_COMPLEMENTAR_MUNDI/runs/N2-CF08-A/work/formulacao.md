# Formulação MILP exata do problema P2 público

A fonte única dos dados é `shared/problema_p2_public.json` (versão `p2-public-problem-v3-semantic-closed`). O parâmetro de execução é \(\epsilon_{FWIT}\). Maximiza-se \(FOPT\), sujeito exatamente às restrições públicas, incluindo a extensão experimental.

## Variáveis e equações físicas publicadas

Seja \(q_i\) a vazão solicitada e \(r_i\) a realizada. Impõem-se \(q_1=79.5\), os intervalos públicos de \(q_2,\ldots,q_8\) e \(\sum_i q_i\le636\). Definem-se

\[
 Q=(\sum_i q_i-600)/20,\quad o_i=(q_i-80)/20,\quad
 R=\sum_i r_i,\quad Z=(R-600)/20.
\]

Cada déficit \(d_i\) usa literalmente os coeficientes de `layer1_deficit_models`, com `own2_INJECT3` e `Q2` avaliadas por interpolação linear dos nós públicos. Os modelos vazios dão \(d_i=0\). Para cada poço, \(c_i=\operatorname{clip}(d_i,0,q_i)\) e \(r_i=q_i-c_i\). Por fim,

\[
 FOPT=501555.5938340376+\sum_{i=1}^8\beta_i(r_i-80)/20
       -167.73716538798362\,\operatorname{PWL}_{Z2}(Z),
\]
\[
 FWIT=2159936.0100392425+71980.73309472566\,Z,
 \qquad FWIT\le\epsilon_{FWIT}.
\]

Os oito \(\beta_i\) são lidos sem alteração do arquivo público. `Z2` é a interpolação publicada, não \(Z^2\).

## Grafo exato das interpolações

Para cada uma das três funções tabuladas (`own2_INJECT3`, `Q2`, `Z2`), sejam \((x_j,v_j)\) os nós consecutivos. Introduzem-se binárias \(b_j\) e pesos contínuos \(t_j\):

\[
 \sum_j b_j=1,\qquad 0\le t_j\le b_j,
\]
\[
 x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\qquad
 v=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Essas igualdades descrevem exatamente cada segmento, inclusive seus extremos, sem extrapolação. Os limites da variável \(v\) são o mínimo e máximo dos valores tabulados e decorrem do próprio grafo.

## Grafo exato do recorte

Para cada déficit não nulo, três binárias \(a_{i0},a_{i1},a_{i2}\) somam 1. Elas selecionam, respectivamente, \(d_i\le0,c_i=0\); \(d_i\ge0,c_i=d_i\); e \(d_i\ge q_i,c_i=q_i\). Em todas as alternativas \(0\le c_i\le q_i\). Em \(d_i=0\) ou \(d_i=q_i\), as alternativas adjacentes podem coincidir, como exige a função de recorte.

A implementação usa as seguintes desigualdades de Big-M. Com \(L_i,U_i\) dos limites auxiliares de déficit, arredondados para fora em \(10^{-6}\), e \(H_i\) o limite superior do domínio de \(q_i\), escreve-se \(M_i=H_i-L_i\):

\[
 d_i+U_i a_{i0}\le U_i,\quad d_i-L_i a_{i0}\ge0,\quad
 d_i-q_i+(L_i-H_i)a_{i2}\ge L_i-H_i,
\]
\[
 c_i+H_i a_{i0}\le H_i,\quad
 -M_i(1-a_{i1})\le c_i-d_i\le M_i(1-a_{i1}),
\]
\[
 -H_i(1-a_{i2})\le c_i-q_i\le H_i(1-a_{i2}),\qquad c_i\le q_i.
\]

Os limites `deficit_bounds` servem **somente** para validar Big-M; não há linhas \(L_i\le d_i\le U_i\) no MILP. `realized_bounds` também não é imposto. Os limites de domínio de \(q_i\), e os limites semânticos \(0\le c_i\le q_i\), sustentam os demais Big-M. WBHP é uma validação externa e não entra no modelo.

## Extensão experimental

Para \(i\in\{6,7,8\}\), a binária \(y_i\) obedece

\[
 q_i\le90+(H_i-90)y_i,\qquad
 q_i\ge L_i^{q}+(90-L_i^{q})y_i.
\]

Assim, \(y_i=0\) permite \(q_i\le90\), e \(y_i=1\) permite \(q_i\ge90\); ambos são permitidos em 90. Também se impõem \(q_6+q_7+q_8\le300\) e \(y_6+y_7+y_8\le2\). Os domínios originais continuam válidos.

## Execução e arquivos

`python3 solve.py --epsilon VALUE --output FILE` usa SciPy/HiGHS. O JSON de saída contém estado, parâmetro, solicitações, realizações, \(R\), \(FOPT\), \(FWIT\), `solver_gap` e `regimes`. `model.json` serializa todas as variáveis, linhas e coeficientes do MILP; a linha `epsilon_FWIT` contém o marcador do parâmetro. `evidence.json` contém resultados das cinco candidatas públicas e verificações independentes das fórmulas interpoladas e do recorte.
