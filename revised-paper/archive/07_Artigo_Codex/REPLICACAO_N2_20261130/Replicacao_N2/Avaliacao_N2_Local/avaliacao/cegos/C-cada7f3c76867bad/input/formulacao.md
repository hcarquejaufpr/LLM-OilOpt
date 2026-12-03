# Formulação MILP do problema público P2

Fonte única: shared/problema_p2_public.json (esquema p2-public-problem-v3-semantic-closed). O horizonte de 3600 dias é metadado; FOPT e FWIT já são definidos pelas equações públicas.

## Variáveis e conjunto viável

Para cada poço $i=1,\ldots,8$, $q_i$ é a taxa solicitada e $r_i$ a realizada. Fixamos $q_1=79.5$; os outros $q_i$ pertencem aos intervalos públicos. Impomos $\sum_i q_i\le636$. Definimos $Q=(\sum_iq_i-600)/20$, $o_3=(q_3-80)/20$, $R=\sum_i r_i$ e $Z=(R-600)/20$.

Os déficits são exatamente as expressões em layer1_deficit_models:

$$
d_i=a_i+b_i(q_i-80)/20+c_iQ+u_iP_{o^2}(o_3)+v_iP_{Q^2}(Q).
$$

Coeficientes ausentes valem zero; os dois últimos termos aparecem somente para INJECT3. Cada $P$ é a interpolação **linear** entre nós e valores públicos. Nos poços com modelo vazio, $r_i=q_i$. Nos demais, $r_i=q_i-\min\{\max(d_i,0),q_i\}$.

Para representar cada grafo PWL com nós $(x_k,v_k)$, criamos uma binária $s_k$ e uma fração contínua $t_k$ por segmento:

$$
\sum_k s_k=1,\quad 0\le t_k\le s_k,\quad
x=\sum_k[x_ks_k+(x_{k+1}-x_k)t_k],\quad
P(x)=\sum_k[v_ks_k+(v_{k+1}-v_k)t_k].
$$

Há um único segmento ativo, com ambos os segmentos adjacentes admissíveis em um nó. Não há extrapolação nem substituição por quadrática. Usamos esse grafo em own2_INJECT3, Q2 e Z2.

Para os déficits não nulos, os limites auxiliares publicados dão $d_i\le U_i<\min q_i$ em cada domínio. Logo, em todo ponto viável, $\min\{\max(d_i,0),q_i\}=\max(d_i,0)$. Com binária $b_i$, a representação exata é

$$
p_i\ge0,\quad p_i\ge d_i,\quad p_i\le U_i b_i,\quad
p_i\le d_i-L_i(1-b_i),\quad r_i=q_i-p_i.
$$

$L_i,U_i$ são os limites auxiliares publicados arredondados para fora em $10^{-7}$ somente nos coeficientes Big-M. Não impomos restrições adicionais sobre deficit_bounds ou realized_bounds.

## Extensão experimental pública

Para $i\in\{6,7,8\}$, $y_i\in\{0,1\}$. Com limites originais $l_i,u_i$ e limiar $T=90$, impomos $q_i\le T+(u_i-T)y_i$ e $q_i\ge l_i+(T-l_i)y_i$. Em $q_i=T$, ambos os regimes são admissíveis. Também impomos $\sum_{i=6}^8 y_i\le2$ e $q_6+q_7+q_8\le300$. Os domínios originais continuam vigentes. Esta extensão contém restrições matemáticas experimentais, sem validação física nova.

## Objetivo e parâmetro

$$
\max\ FOPT=501555.5938340376+
\sum_{i=1}^8\beta_i(r_i-80)/20
-167.73716538798362P_{Z^2}(Z),
$$

onde cada $\beta_i$ vem de layer2.FOPT.coefficients. A restrição parametrizada é

$$
FWIT=2159936.0100392425+71980.73309472566Z\le\epsilon_{FWIT}.
$$

O solver minimiza -FOPT, equivalente à maximização acima. solver_gap é o gap MIP relativo reportado pelo HiGHS via SciPy. optimal corresponde ao status de otimalidade do solver, sujeito à precisão numérica usual de MILP. WBHP é apenas validação física externa e não entra no modelo.

## Implementação

solve.py lê somente o JSON público local, constrói o MILP com scipy.optimize.milp e recebe --epsilon VALUE --output FILE. Em solução viável, escreve os oito $q_i$, os oito $r_i$, $R$, FOPT, FWIT, gap e os três regimes. Em inviabilidade ou erro do solver, escreve status, epsilon, mensagem e gap nulo, com código de saída 2. Esse erro é um resultado experimental explícito.
