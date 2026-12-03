# Formulação MILP exata do problema P2 público

Fonte única de parâmetros: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). A implementação está em `solve.py`; `model.json` contém a matriz MILP expandida, parametrizada por `epsilon_FWIT`. A extensão experimental presente no JSON público é aplicada.

## Variáveis e funções

Para cada poço (i=1,…,8), (q_i) é a vazão solicitada e (r_i) a realizada. (q_1=79{,}5), os demais (q_i) pertencem aos intervalos públicos e (∑_iq_i\le636). Defina

\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
Z=(\sum_ir_i-600)/20.
\]

Cada déficit (d_i) é a combinação linear dos coeficientes públicos de `layer1_deficit_models`, usando (o_i,Q) e, em (i=3), as funções **lineares por trechos** públicas `own2_INJECT3(o_3)` e `Q2(Q)`. Para poços com modelo vazio, (d_i=0). Mantém-se exatamente

\[
c_i=\operatorname{clip}(d_i,0,q_i),\qquad r_i=q_i-c_i.
\]

Os limites auxiliares públicos dão (d_i\le U_i<\underline q_i\le q_i) para todos os poços com déficit não nulo. Portanto, em todo ponto admissível, (c_i=\max(0,d_i)), inclusive nos pontos (d_i=0). Essa equivalência dispensa um ramo impossível de saturação em (q_i); **não** se impõem `deficit_bounds` nem `realized_bounds` como restrições. Para cada um desses poços, com limite inferior válido (L_i\le0), limite superior válido (U_i\ge0) e binária (b_i), usa-se:

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i b_i,\quad
c_i\le d_i-L_i(1-b_i).
\]

Quando (b_i=0), segue (c_i=0,d_i\le0); quando (b_i=1), segue (c_i=d_i,d_i\ge0). Os limites (L_i,U_i) aparecem somente nos valores Big-M dessas desigualdades.

## Interpolação exata

Cada uma das três tabelas públicas (`own2_INJECT3`, `Q2`, `Z2`) é representada pelo gráfico da interpolação linear entre nós consecutivos. Para cada segmento (j), há uma binária (s_j) e pesos não negativos (a_j,b_j):

\[
\sum_js_j=1,\quad a_j+b_j=s_j,\quad
x=\sum_j(x_j a_j+x_{j+1}b_j),\quad
f(x)=\sum_j(v_j a_j+v_{j+1}b_j).
\]

Assim, um único segmento é selecionado, os nós são compartilhados sem descontinuidade e não há extrapolação. Os valores tabelados são usados literalmente, sem substituição por (x^2). As faixas dos nós cobrem os argumentos implicados pelas vazões admissíveis e pelos limites auxiliares válidos.

## Regimes experimentais

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}) e (T=90). Mantidos os domínios originais (\underline q_i\le q_i\le\overline q_i), as desigualdades

\[
q_i\le T+(\overline q_i-T)y_i,\qquad
q_i\ge\underline q_i+(T-\underline q_i)y_i
\]

impõem (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90). Ambas as escolhas são permitidas em (q_i=90). Também se impõem (\sum_{i=6}^8 y_i\le2) e (q_6+q_7+q_8\le300), conforme a extensão pública.

## Camada 2 e objetivo

Com (g_Z(Z)) sendo a interpolação pública `Z2`,

\[
\mathrm{FOPT}=\alpha_F+\sum_{i=1}^8\beta_i(r_i-80)/20+\beta_{Z2}g_Z(Z),
\qquad
\mathrm{FWIT}=\alpha_W+\beta_ZZ.
\]

Maximiza-se FOPT sob (\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}). Todos os coeficientes vêm do JSON público. `WBHP_limit_bar=420` é validação física externa, sem restrição MILP. `solver_gap` certifica apenas o ótimo do MILP formulado.

## Execução

`python3 solve.py --epsilon VALUE --output FILE`

Requer Python 3, NumPy e SciPy com `scipy.optimize.milp`. A saída JSON contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R` (soma das realizadas), `FOPT`, `FWIT`, `solver_gap` e `regimes`. Em inviabilidade, os campos de solução são `null`. O código recompõe as duas funções finais diretamente das vazões solicitadas e sinaliza `validation_error` se o desvio passar de `1e-4`.
