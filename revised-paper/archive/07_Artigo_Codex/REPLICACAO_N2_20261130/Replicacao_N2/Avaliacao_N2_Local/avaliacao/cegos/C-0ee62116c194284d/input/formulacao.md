# Formulação MILP exata — P2 público v3

Fonte única: `shared/problema_p2_public.json`. O parâmetro de entrada é `epsilon_FWIT`. A função objetivo é maximizar FOPT. A extensão experimental publicada de regimes é aplicada em todas as execuções desta implementação.

## Variáveis e conjunto viável

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. (q_1=79.5); (q_2,ldots,q_8) obedecem exatamente aos intervalos `decision_variables.domains`. Impõe-se (sum_i q_i\le 636). Definem-se (Q=(sum_i q_i-600)/20), (o_i=(q_i-80)/20), (R=sum_i r_i), (Z=(R-600)/20) e (a_i=(r_i-80)/20).

Os déficits usam os coeficientes publicados de `layer1_deficit_models`, com (o_3^2) e (Q^2) substituídos **pelas interpolações lineares publicadas**, não por quadráticas. Para cada poço, (r_i=q_i-\operatorname{clip}(d_i,0,q_i)). Nos poços sem modelo de déficit, (d_i=0) e (r_i=q_i).

Para cada poço com déficit, o limite superior auxiliar publicado satisfaz (U_i<\min q_i). Logo, em todo o conjunto viável original, (operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). A variável (c_i) representa esse máximo por um binário (b_i) e as inequações

\[
 c_i\ge 0,\quad c_i\ge d_i,\quad
 c_i\le d_i-L_i(1-b_i),\quad c_i\le U_i b_i,\quad r_i=q_i-c_i.
\]

(L_i,U_i) vêm de `deficit_bounds` apenas como constantes Big-M. `deficit_bounds` e `realized_bounds` não são impostas como restrições adicionais.

## Interpolações exatas

Para cada tabela PWL `own2_INJECT3`, `Q2` e `Z2`, com nós ((x_j,v_j)), um único segmento (j) é selecionado: (s_j\in\{0,1\}), (0\le t_j\le s_j), (sum_j s_j=1). O argumento (x) e a imagem (v) satisfazem

\[
 x=\sum_j[x_j s_j+(x_{j+1}-x_j)t_j],\qquad
 v=\sum_j[v_j s_j+(v_{j+1}-v_j)t_j].
\]

Isto reproduz exatamente a interpolação entre nós consecutivos e impede extrapolação. Em um nó, qualquer dos dois segmentos adjacentes representa o mesmo valor. Os domínios publicados das tabelas cobrem os argumentos possíveis do problema original; a tabela `Z2` cobre inclusive o limite inferior conservador derivado dos limites auxiliares de déficit.

## FOPT, FWIT e regimes

FOPT é a expressão publicada `intercept + sum(beta_i*a_i) + beta_Z2*PWL_Z2(Z)`. FWIT é `intercept + beta_Z*Z`, e (\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}).

A extensão experimental para `INJECT6`, `INJECT7` e `INJECT8` usa (y_i\in\{0,1\}) e limiar (T=90):

\[
 q_i\le T+(u_i-T)y_i,\qquad
 q_i\ge \ell_i+(T-\ell_i)y_i,
 \qquad \sum_{i=6}^8 q_i\le 300,\qquad \sum_{i=6}^8 y_i\le 2.
\]

Assim (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90); ambos são admissíveis em (q_i=90). Os domínios originais continuam aplicados. WBHP é somente validação física externa e não entra no MILP.

## Implementação e precisão

`solve.py` monta essas equações como um MILP e usa `scipy.optimize.milp` (HiGHS). `solver_gap` é o gap relativo retornado pelo solver. A palavra "exata" qualifica a representação matemática linear inteira das funções publicadas; os valores numéricos do solver estão sujeitos às tolerâncias de ponto flutuante. Um status ótimo é ótimo global deste MILP formulado, não uma afirmação de ótimo físico global.
