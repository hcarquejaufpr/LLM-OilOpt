# Formulação MILP exata para o problema P2 público

Fonte exclusiva: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). Os coeficientes, nós e valores das funções lineares por partes são lidos desse arquivo em tempo de execução.

## Variáveis e conjunto viável

Para cada poço \(i\), \(q_i\) é a vazão solicitada, \(d_i\) é o déficit e \(r_i\) é a vazão realizada. Impõem-se somente \(q_1=79.5\), os domínios públicos de \(q_2,\ldots,q_8\), \(\sum_i q_i\le636\), as equações abaixo e \(FWIT\le\epsilon_{FWIT}\). Defina

\[
Q=(\sum_i q_i-600)/20,\quad o_i=(q_i-80)/20,\quad
Z=(\sum_i r_i-600)/20,\quad a_i=(r_i-80)/20.
\]

Os déficits são exatamente os modelos públicos da primeira camada:

\[
\begin{aligned}
d_1 &=1.1713666838726333+0.595529655325077Q,\\
d_2&=d_4=d_5=0,\\
d_3&=-0.015303143431095477+0.19911165548663023o_3
-0.006664634656562543Q+0.17884392421295806P_{o^2}(o_3)
+0.019654062343378798P_{Q^2}(Q),\\
d_6&=1.237674360935837+2.0895406180704765o_6+0.1880912450856571Q,\\
d_7&=0.5982398897849602+1.3233182936757202o_7-0.012674986258828236Q,\\
d_8&=1.6365876680135958+2.450483665840999o_8+0.15031172964269102Q.
\end{aligned}
\]

Cada \(P\) é a interpolação **linear** entre pares públicos de nó e valor, sem extrapolação. Nenhuma expressão quadrática substitui a interpolação.

Para cada modelo de déficit não nulo, introduza \(s_i=\operatorname{clip}(d_i,0,q_i)\) e uma variável binária \(b_i\) para o regime de déficit positivo. Cada limite superior público \(U_i\) é estritamente inferior ao mínimo de \(q_i\). Portanto, o ramo \(d_i\ge q_i\) é inalcançável nesta instância e \(s_i=\max(d_i,0)\) preserva exatamente a definição de clip. Usando os limites públicos \(L_i,U_i\), ampliados para fora em \(10^{-8}\) por arredondamento decimal:

\[
r_i=q_i-s_i,\quad s_i\ge0,\quad s_i\ge d_i,\quad
s_i\le d_i-L_i(1-b_i),\quad s_i\le U_i b_i,\quad b_i\in\{0,1\}.
\]

Para \(i=2,4,5\), \(r_i=q_i\) e \(b_i=0\) no relatório. Os campos `deficit_bounds` e `realized_bounds` **não são restrições** sobre \(d_i\) ou \(r_i\); os primeiros apenas definem constantes Big-M válidas. `WBHP` permanece validação externa.

## Grafo de cada interpolação

Para nós consecutivos \((x_k,y_k)\), introduza binárias \(z_k\) e contínuas \(t_k\):

\[
\sum_k z_k=1,\quad 0\le t_k\le z_k,\quad
x=\sum_k[x_kz_k+(x_{k+1}-x_k)t_k],\quad
y=\sum_k[y_kz_k+(y_{k+1}-y_k)t_k].
\]

O grafo é usado separadamente para \(P_{o^2}(o_3)\), \(P_{Q^2}(Q)\) e \(P_{Z^2}(Z)\). Os nós cobrem todos os argumentos atingíveis. Em particular, toda derivada unilateral de \(R=\sum_i r_i\) em relação a qualquer \(q_j\) é positiva: a soma dos limites superiores das derivadas positivas dos déficits é inferior a 0.173, logo \(\partial R/\partial q_j>0.827\). Nos limites inferiores de todos os \(q_i\), a avaliação direta dá \(Z=-9.030124665830405\), acima do primeiro nó Z, \(-10.085089006201\). Ainda, \(Z\le(636-600)/20=1.8\), o último nó. Assim, o grafo não exclui decisões viáveis.

## Objetivo

Com os coeficientes públicos \(\beta_i\),

\[
FOPT=501555.5938340376+\sum_{i=1}^{8}\beta_i a_i
-167.73716538798362P_{Z^2}(Z),
\]

onde \((\beta_1,\ldots,\beta_8)=(-14719.837617462217,235.1707114443161,1599.6347095184774,318.9085949158334,570.0842702497193,1606.473270241966,1703.0746679149643,1783.656679566027)\). Também,

\[
FWIT=2159936.0100392425+71980.73309472566Z.
\]

Maximize \(FOPT\) sujeito a \(FWIT\le\epsilon_{FWIT}\). O campo `R` é \(\sum_i r_i\). `regimes[i]=1` indica o ramo de déficit positivo; em \(d_i=0\), ambos os valores binários descrevem o mesmo ponto físico. HiGHS resolve o MILP via SciPy. Os gaps e status são reportados pelo solver, sujeitos às tolerâncias numéricas usuais.

Execução: `python3 solve.py --epsilon VALUE --output FILE`.

