# Formulação MILP do problema P2 público

Fonte exclusiva dos dados: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). O parâmetro de entrada é `epsilon_FWIT`. O objetivo é maximizar `FOPT` exatamente como definido pelo modelo público.

## Variáveis e conjunto viável

Para cada poço $i$, $q_i$ é a vazão solicitada e $r_i$ a realizada. `INJECT1` tem $q_1=79{,}5$; os demais $q_i$ obedecem exclusivamente aos domínios públicos. Impõe-se $\sum_i q_i\leq636$. Definem-se $Q=(\sum_i q_i-600)/20$, $o_3=(q_3-80)/20$, $R=\sum_i r_i$ e $Z=(R-600)/20$.

As expressões de déficit $d_i$ são as combinações afins dos coeficientes `layer1_deficit_models`. Para `INJECT3`, os termos `own2` e `Q2` multiplicam **valores interpolados** das tabelas públicas nos argumentos $o_3$ e $Q$. Coeficientes ausentes são zero. A relação física do modelo é $r_i=q_i-\operatorname{clip}(d_i,0,q_i)$.

Os limites superiores públicos de déficit são menores que os limites inferiores dos respectivos $q_i$: o maior é $5{,}8892<59{,}5$ para `INJECT8`; para `INJECT1`, $2{,}2434<79{,}5$. Assim, em todo o domínio, $\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)$. A formulação usa uma variável $p_i=\max(d_i,0)$ e $r_i=q_i-p_i$; isto preserva a definição com `clip`, inclusive nos pontos de igualdade. Para os poços de déficit identicamente nulo, $r_i=q_i$.

Para cada déficit não nulo, $L_i,U_i$ são `deficit_bounds` e $a_i\in\{0,1\}$. As linhas são

\[
p_i\geq0,\quad p_i\geq d_i,\quad p_i\leq U_i a_i,\quad
p_i\leq d_i-L_i(1-a_i),\quad r_i=q_i-p_i.
\]

Os limites $L_i,U_i$ são usados apenas como constantes Big-M. Não há linhas $L_i\leq d_i\leq U_i$, nem limites de variável para $d_i$. `realized_bounds` não geram linhas ou limites de variável.

## Interpolação linear exata

Para cada tabela pública de nós $(x_j,v_j)$, cria-se um binário $b_j$ e uma fração contínua $t_j$ por segmento consecutivo, com $\sum_j b_j=1$ e $0\leq t_j\leq b_j$. O argumento $x$ e o valor interpolado $v$ satisfazem

\[
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\qquad
v=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Essa construção representa precisamente a união dos segmentos lineares, sem extrapolação, para `own2_INJECT3`, `Q2` e `Z2`. Os valores tabulados são usados literalmente; nenhuma função quadrática os substitui.

## Camada 2, objetivo e regimes

Com $s_i=(r_i-80)/20$, a função objetivo é

\[
\max\;FOPT=\beta_0+\sum_i\beta_i s_i+\beta_{Z2}\,\operatorname{PWL}_{Z2}(Z).
\]

Impõe-se somente a restrição pública $FWIT=\gamma_0+\gamma_Z Z\leq\epsilon_{FWIT}$. Os coeficientes são lidos do JSON público a cada execução. A implementação maximiza a parte variável de `FOPT` por minimização de seu negativo; a constante não altera o argmax.

A extensão experimental presente no JSON é aplicada. Para cada $i\in\{6,7,8\}$, $y_i\in\{0,1\}$, com limite inferior público $l_i$, superior $u_i$ e limiar $T=90$:

\[
q_i\leq T+(u_i-T)y_i,\qquad q_i\geq l_i+(T-l_i)y_i.
\]

Logo $y_i=0\Rightarrow q_i\leq90$, $y_i=1\Rightarrow q_i\geq90$, e ambos são permitidos em $q_i=90$. Acrescentam-se $\sum_{i=6}^8 y_i\leq2$ e $\sum_{i=6}^8q_i\leq300$, conforme a extensão pública. WBHP é apenas validação externa e não integra o MILP.

## Implementação e saída

`solve.py` monta 154 variáveis (63 binárias) e 109 linhas para o esquema público atual e resolve com `scipy.optimize.milp`/HiGHS. O comando é `python3 solve.py --epsilon VALUE --output FILE`. A saída JSON contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, pela extensão experimental, `regimes`. Uma instância inviável ou uma falha do solver termina com erro e não produz resultado declarado ótimo. Os valores relatados de `realized`, `FOPT` e `FWIT` são reavaliados pelas funções públicas no ponto retornado, para evitar acumular resíduos das linhas do solver.
