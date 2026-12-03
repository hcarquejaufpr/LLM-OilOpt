# Formulação MILP exata do problema público P2

`solve.py` lê `shared/problema_p2_public.json` e maximiza FOPT para o parâmetro `epsilon_FWIT`. `model.json` contém a matriz linear do caso público, com o limite de FWIT marcado como parâmetro.

## Variáveis e conjunto viável

Para cada poço $i$, $q_i$ é a vazão solicitada, $d_i$ o déficit, $c_i$ o déficit aplicado e $r_i$ a vazão realizada. Impõem-se somente $q_1=79.5$, os intervalos públicos de $q_2,\ldots,q_8$, $\sum_i q_i\le636$ e $FWIT\le\epsilon_{FWIT}$, além das igualdades que definem as funções. Os limites auxiliares de déficit e vazão realizada servem apenas à prova das constantes Big-M; WBHP não aparece no MILP.

Defina \(Q=(\sum_iq_i-600)/20\), \(o_i=(q_i-80)/20\), \(R=\sum_i r_i\) e \(Z=(R-600)/20\). Cada déficit usa exatamente os coeficientes públicos:

\[
d_i=a_i+b_i o_i+c_i Q+\mathbf1_{i=3}\{e_i P_{own2}(o_i)+f_i P_{Q2}(Q)\}.
\]

Coeficientes ausentes são zero. Os números e nós de interpolação são lidos do JSON público, sem aproximar as funções por quadráticas.

## Grafo de interpolação

Para cada função pública \(P(x)\) com nós \((x_j,y_j)\), crie uma binária \(s_j\) e uma contínua \(t_j\) por segmento:

\[
\sum_j s_j=1,\quad 0\le t_j\le s_j,\quad
x=\sum_j[x_j s_j+(x_{j+1}-x_j)t_j],\quad
P(x)=\sum_j[y_j s_j+(y_{j+1}-y_j)t_j].
\]

Isto seleciona um único segmento e reproduz sua interpolação linear, inclusive nas extremidades compartilhadas. A construção é usada separadamente para `own2_INJECT3`, `Q2` e `Z2`. Os domínios públicos de $q$ e os limites válidos derivados para $r$ colocam os argumentos dentro dos nós extremos; não há extrapolação.

## Recorte do déficit

Para déficit potencialmente não nulo, use $b_i\in\{0,1\}$, $c_i\ge0$, $c_i\ge d_i$ e

\[
c_i\le d_i+M_i^-(1-b_i),\qquad c_i\le M_i^+ b_i,
\]

onde $M_i^- = \max(0,-L_i)+10^{-7}$ e $M_i^+=\max(0,U_i)+10^{-7}$; $[L_i,U_i]$ são os limites auxiliares públicos. Logo $c_i=\max(d_i,0)$. Para os três poços com déficit identicamente zero, $r_i=q_i$. Nos demais, $r_i=q_i-c_i$. Como todo $U_i<\min q_i$, vale $c_i\le q_i$ em todo o domínio; assim $r_i=q_i-\operatorname{clip}(d_i,0,q_i)$ exatamente. Nenhum $L_i$, $U_i$ ou limite auxiliar de $r_i$ é imposto como restrição independente.

## Respostas e objetivo

Com \(P_{Z2}\) definido pelo grafo acima e coeficientes públicos \(\alpha,\beta_i,\gamma,\eta,\theta\):

\[
FOPT=\alpha+\sum_{i=1}^8\beta_i(r_i-80)/20+\gamma P_{Z2}(Z),
\qquad FWIT=\eta+\theta Z.
\]

O MILP maximiza FOPT sujeito a \(FWIT\le\epsilon_{FWIT}\). O retorno `solver_gap` é o gap relativo informado pelo HiGHS. Caso o JSON público contenha `experimental_extension`, o modelo adiciona suas binárias de regime, limites de grupo e cardinalidade e retorna `regimes`.

Execução: `python3 solve.py --epsilon 1943993.810755 --output resultado.json`.
