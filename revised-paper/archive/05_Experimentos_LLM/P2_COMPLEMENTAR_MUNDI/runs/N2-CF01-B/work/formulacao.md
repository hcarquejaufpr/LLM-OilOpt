# Formulação MILP exata do problema P2 público

## Domínio e restrições

Os dados são lidos de shared/problema_p2_public.json. Cada vazão solicitada $q_i$ usa o intervalo público, com $q_1=79{,}5$ e $\sum_iq_i\le636$. As vazões realizadas são $r_i$. Definem-se

$$
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_i r_i,\quad Z=(R-600)/20,\quad u_i=(r_i-80)/20.
$$

Na extensão experimental, para $i\in\{6,7,8\}$, há $y_i\in\{0,1\}$, $\sum y_i\le2$ e $q_6+q_7+q_8\le300$. Com o domínio $[L_i,U_i]$, as implicações $y_i=0\Rightarrow q_i\le90$ e $y_i=1\Rightarrow q_i\ge90$ são

$$
q_i-(U_i-90)y_i\le90,\qquad q_i-(90-L_i)y_i\ge L_i.
$$

Ambos os regimes são permitidos em $q_i=90$.

## Interpolação linear exata

Para cada função pública own2_INJECT3, Q2 e Z2, sejam $(x_j,v_j)$ os nós e valores. Uma binária $b_j$ seleciona um segmento e $t_j$ é sua fração: $\sum_jb_j=1$, $0\le t_j\le b_j$,

$$
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\qquad
v=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
$$

Essas equações descrevem exatamente o gráfico interpolado, inclusive os nós compartilhados. Não há extrapolação. Os valores tabulados são usados literalmente; nenhuma função quadrática os substitui.

## Déficit e recorte

Cada déficit $d_i$ segue exatamente layer1_deficit_models; para o poço 3, os termos own2 e Q2 usam as funções interpoladas acima. Um modelo vazio dá $d_i=0$. A definição pública é $r_i=q_i-\operatorname{clip}(d_i,0,q_i)$.

Os limites auxiliares públicos satisfazem $d_i^{\max}<L_i$ em todos os poços. Logo $d_i<q_i$ em todo o domínio original e $\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)$. Isso apenas elimina um ramo impossível; os limites auxiliares de déficit e vazão realizada não são impostos como restrições.

Para cada déficit não nulo, $c_i=\max(d_i,0)$ é representado por uma binária $h_i$ e

$$
c_i\ge0,\quad c_i\ge d_i,\quad
c_i-d_i-d_i^{\min}h_i\le-d_i^{\min},\quad
c_i-d_i^{\max}h_i\le0,\quad r_i=q_i-c_i.
$$

Se $h_i=0$, resulta $c_i=0$; se $h_i=1$, resulta $c_i=d_i$. Os limites $d_i^{\min},d_i^{\max}$ só dimensionam Big-M. Para modelos vazios, $r_i=q_i$.

## Objetivo e parâmetro

Com os coeficientes públicos, maximiza-se

$$
FOPT=a_0+\sum_{i=1}^{8}a_i u_i+a_{Z2}\operatorname{PWL}_{Z2}(Z)
$$

sujeito a $FWIT=f_0+f_Z Z\le\epsilon_{FWIT}$. A matriz em model.json minimiza o negativo da parte variável de FOPT; o termo constante é recolocado no resultado. Sua linha 97 tem limite superior $\epsilon_{FWIT}-f_0$.

solve.py monta o MILP para o epsilon recebido e resolve com HiGHS via scipy.optimize.milp. A saída contém status, epsilon_FWIT, requested, realized, R, FOPT, FWIT, solver_gap e regimes. WBHP é só validação física externa no enunciado e não entra no MILP.
