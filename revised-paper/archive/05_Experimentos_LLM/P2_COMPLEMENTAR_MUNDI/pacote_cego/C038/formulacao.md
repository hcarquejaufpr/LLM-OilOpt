# Formulação MILP exata do problema público P2

## Modelo principal

Seja \(q_i\) a vazão solicitada, \(d_i\) o déficit, \(c_i\) o déficit recortado e \(r_i\) a vazão realizada. O modelo maximiza \(\mathrm{FOPT}\) para um valor fornecido de \(\epsilon_{\mathrm{FWIT}}\). Os domínios de \(q_i\), \(q_1=79{,}5\), a capacidade \(\sum_iq_i\le636\) e todos os coeficientes são lidos de `shared/problema_p2_public.json`.

As características são

\[
Q=(\sum_iq_i-600)/20,\qquad o_i=(q_i-80)/20,
\qquad Z=(\sum_ir_i-600)/20,\qquad a_i=(r_i-80)/20.
\]

Cada déficit \(d_i\) é exatamente a expressão de `layer1_deficit_models`, com `own2_INJECT3` e `Q2` obtidos pelas interpolações lineares publicadas. Os modelos vazios dão \(d_i=0\) e \(r_i=q_i\). Para os demais, \(r_i=q_i-c_i\), onde \(c_i=\operatorname{clip}(d_i,0,q_i)\).

Os limites superiores públicos de todos os déficits são menores que os respectivos limites inferiores de \(q_i\). Logo, em todo o domínio original, \(\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)\). Esta identidade elimina apenas um ramo matematicamente impossível; os limites auxiliares de déficit não são impostos como restrições. Com \(L_i,U_i\) de `deficit_bounds` e binária \(b_i\), a formulação exata é

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i b_i,
\quad c_i\le d_i-L_i(1-b_i),\quad b_i\in\{0,1\}.
\]

Também não se impõem `realized_bounds` ou o limite de WBHP.

## Interpolação linear exata

Para cada tabela pública com nós \((x_j,v_j)\), há uma binária \(s_j\) e uma fração contínua \(t_j\) por segmento \(j=0,\ldots,n-2\):

\[
\sum_js_j=1,\quad 0\le t_j\le s_j,\quad
x=\sum_j[x_js_j+(x_{j+1}-x_j)t_j],\quad
v=\sum_j[v_js_j+(v_{j+1}-v_j)t_j].
\]

Isto representa exatamente o gráfico interpolado, inclusive os nós compartilhados, sem extrapolação. É aplicado separadamente a `own2_INJECT3`, `Q2` e `Z2`; os valores publicados são usados literalmente, sem substituição por quadráticas.

## Funções da segunda camada

Com os coeficientes públicos \(\beta\), o modelo contém as igualdades

\[
\mathrm{FOPT}=\beta_0+\sum_{i=1}^{8}\beta_i a_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\qquad
\mathrm{FWIT}=\gamma_0+\gamma_Z Z,
\]

e \(\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}\). A função objetivo é maximizar `FOPT`.

## Extensão experimental

`--experimental-regimes` ativa somente as restrições de `experimental_extension`. Para \(i\in\{6,7,8\}\), com \(l_i,u_i\) do domínio original, limiar \(T=90\) e binária \(y_i\):

\[
q_i\le T+(u_i-T)y_i,\qquad
q_i\ge l_i+(T-l_i)y_i,\qquad
\sum_{i=6}^8y_i\le2,\qquad
\sum_{i=6}^8q_i\le300.
\]

Ambos os valores de \(y_i\) são possíveis quando \(q_i=T\). A saída inclui `regimes` somente nessa execução. A extensão é uma restrição matemática experimental e não uma validação física.

## Execução e artefatos

`python3 solve.py --epsilon VALUE --output FILE` resolve o modelo principal. Acrescentar `--experimental-regimes` resolve a extensão. O programa usa `scipy.optimize.milp` com HiGHS e reporta o desvio relativo do resolvedor em `solver_gap`. Uma solução retornada é conferida novamente por avaliação independente dos déficits, recorte e interpolações.

`model.json` registra a matriz esparsa do MILP principal e da extensão, incluindo variáveis, domínios, linhas e a linha paramétrica de epsilon. `evidence.json` registra as execuções para os cinco valores públicos de epsilon nos dois modelos e uma sondagem inviável. A precisão numérica segue as tolerâncias de ponto flutuante do resolvedor.
