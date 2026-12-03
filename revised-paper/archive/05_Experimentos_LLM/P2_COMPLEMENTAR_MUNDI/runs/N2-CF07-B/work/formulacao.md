# Formulação MILP exata do problema público P2

Fonte de dados: `shared/problema_p2_public.json`. O parâmetro de entrada é
\(\epsilon_{FWIT}\). O objetivo é maximizar FOPT. Todas as constantes abaixo
são lidas do arquivo público, sem arredondamento ou ajuste dos nós.

## Variáveis e domínio

Para cada poço \(i\), \(q_i\) é a vazão solicitada, \(d_i\) o déficit,
\(c_i\) o déficit recortado e \(r_i\) a vazão realizada. Impõe-se
\(q_1=79.5\), os intervalos públicos para \(q_2,\ldots,q_8\) e
\(\sum_i q_i\le636\). As variáveis \(Q=(\sum_i q_i-600)/20\),
\(u_3=(q_3-80)/20\) e \(Z=(\sum_i r_i-600)/20\) são definidas por igualdades.

## Interpolação linear por partes

Para cada tabela pública \(f\) (own2_INJECT3, Q2 e Z2), com nós
\((x_j,v_j)\), há uma binária \(b_j\) e uma fração contínua
\(0\le t_j\le1\) para cada segmento \(j\). As igualdades e desigualdades
são

\[
\sum_j b_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
f(x)=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Assim, exatamente um segmento é escolhido e o valor é sua interpolação
linear. Nos nós compartilhados, ambos os segmentos adjacentes são válidos e
produzem o mesmo valor. Não há extrapolação. As tabelas são usadas como
fornecidas; seus valores não são substituídos por quadráticas.

## Déficit e realização

Os déficits seguem, literalmente, os coeficientes de `layer1_deficit_models`:

\[
d_i=a_i+b_i(q_i-80)/20+g_i Q
 +\mathbf1_{i=3}\{h_i\operatorname{PWL}_{own2}(u_3)
 +k_i\operatorname{PWL}_{Q2}(Q)\}.
\]

Coeficientes ausentes valem zero. Para os poços 2, 4 e 5, \(d_i=0\) e
\(r_i=q_i\). Para os demais, seja \(L_i,U_i\) o par público em
`deficit_bounds`, e \(a_i^+\) uma binária. O modelo usa

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le d_i-L_i(1-a_i^+),\quad
c_i\le U_i a_i^+,\quad r_i=q_i-c_i.
\]

Essas relações são a representação exata de \(c_i=\max(d_i,0)\) para os
limites válidos \(L_i\le d_i\le U_i\). Cada \(U_i\) é menor que o menor
\(q_i\) de seu domínio. Portanto, para todo ponto viável,
\(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\). Os pares de
`deficit_bounds` servem apenas como constantes Big-M; não há linhas
\(L_i\le d_i\le U_i\) no modelo. `realized_bounds` também não gera
restrições.

## Funções de saída e restrição epsilon

Com \(s_i=(r_i-80)/20\), a função objetivo é

\[
FOPT=\alpha+\sum_{i=1}^{8}\beta_i s_i+
\beta_{Z2}\operatorname{PWL}_{Z2}(Z).
\]

O modelo minimiza o negativo dos termos variáveis dessa expressão.
\(FWIT=\gamma+\delta Z\) e a única restrição epsilon é
\(\delta Z\le\epsilon_{FWIT}-\gamma\). As saídas são reavaliadas
diretamente das fórmulas públicas no ponto \(q\) obtido pelo solver.

## Extensão experimental

Para \(i\in\{6,7,8\}\), há uma binária \(y_i\), com limiares públicos
\(T=90\) e domínio \([l_i,u_i]\):

\[
q_i\le T+(u_i-T)y_i,\qquad
q_i\ge l_i+(T-l_i)y_i,\qquad
\sum_{i=6}^{8}y_i\le2,\qquad
\sum_{i=6}^{8}q_i\le300.
\]

Quando \(y_i=0\), vale \(q_i\le90\); quando \(y_i=1\), vale
\(q_i\ge90\). As duas escolhas são permitidas na igualdade. Os domínios
originais continuam vigentes. O limite WBHP é apenas validação externa e
não entra no MILP.

## Implementação e resultado

`solve.py` constrói a matriz esparsa e chama SciPy/HiGHS com variáveis
inteiras e tolerância relativa de gap de \(10^{-9}\). `model.json` contém
as 153 variáveis, 108 linhas e coeficientes do modelo parametrizado;
na linha `FWIT_epsilon`, o limite superior é
`epsilon_FWIT - 2159936.0100392425`. O arquivo de saída contém os campos
solicitados e, quando a extensão existe, `regimes`. Se o MILP é inviável,
o programa grava `status: infeasible` e valores de solução nulos.
