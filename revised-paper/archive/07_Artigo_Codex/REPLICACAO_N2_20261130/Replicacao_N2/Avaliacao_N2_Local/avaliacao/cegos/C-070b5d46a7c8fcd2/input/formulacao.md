# Formulação MILP do problema público P2

Fonte única dos coeficientes, domínios, nós e valores: `shared/problema_p2_public.json`. O horizonte de 3.600 dias caracteriza o problema, mas não multiplica as funções já fornecidas. O modelo maximiza **FOPT do surrogate**, sem inferir ótimo físico.

## Variáveis e restrições públicas

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada modelada. Fixamos (q_1=79{,}5); os demais (q_i) obedecem exatamente aos intervalos públicos. Impomos (sum_i q_i\leq636). Definimos (Q=(sum_i q_i-600)/20), (o_i=(q_i-80)/20), (R=sum_i r_i), (Z=(R-600)/20). Não usamos WBHP, `deficit_bounds` ou `realized_bounds` como restrições de viabilidade.

Para (i\in\{6,7,8\}), a extensão experimental adiciona (y_i\in\{0,1\}), (q_i\leq90+(u_i-90)y_i), (q_i\geq l_i+(90-l_i)y_i), (sum_i y_i\leq2) e (q_6+q_7+q_8\leq300). Em (q_i=90), ambos os valores binários são permitidos. Os limites (l_i,u_i) são os domínios públicos originais.

## Funções PWL exatas

Para cada tabela `own2_INJECT3`, `Q2` e `Z2`, com nós (x_j) e valores (v_j), criamos um binário (s_j) para cada segmento consecutivo e pesos não negativos (a_j,b_j):

\[
\sum_j s_j=1,\quad a_j+b_j=s_j,\quad
x=\sum_j(x_j a_j+x_{j+1}b_j),\quad
p=\sum_j(v_j a_j+v_{j+1}b_j).
\]

Essa união de segmentos representa exatamente a interpolação linear entre os nós. Não há extrapolação nem substituição pela função quadrática sugerida pelos nomes das tabelas. Os valores de (d_i) vêm dos modelos `layer1_deficit_models`; os termos `own2` e `Q2` de `INJECT3` usam as saídas PWL (p).

## Clipping e segunda camada

A definição pública é (r_i=q_i-\operatorname{clip}(d_i,0,q_i)). Os limites auxiliares públicos certificam (d_i^{\max}<q_i^{\min}) em todos os poços com déficit não nulo. Logo, sobre todo o domínio público, o teto do clipping nunca é atingido e sua expressão exata é (t_i=\max(0,d_i)), (r_i=q_i-t_i). Essa redução preserva inclusive os valores nas fronteiras. Para (d_i\in[L_i,U_i]), (L_i<0<U_i), usamos (z_i\in\{0,1\}) e:

\[
t_i\geq0,\quad t_i\geq d_i,\quad
t_i\leq U_i z_i,\quad
t_i\leq d_i-L_i(1-z_i).
\]

Os limites auxiliares servem apenas para derivar os coeficientes Big-M e validar a redução; não são impostos sobre (d_i) ou (r_i). Para os poços cujo modelo de déficit é vazio, (r_i=q_i).

Finalmente, (FOPT=\alpha+\sum_i\beta_i(r_i-80)/20+\beta_{Z2}p_{Z2}(Z)) e (FWIT=\gamma+\gamma_Z Z), com os coeficientes públicos. Impomos (FWIT\leq\epsilon_{FWIT}) e maximizamos (FOPT). O `solver_gap` reportado é o gap relativo do MILP formulado, não uma medida de erro físico.

## Implementação e validação

`solve.py` constrói essas igualdades e desigualdades com SciPy/HiGHS. A saída JSON contém solução apenas quando o solver comprova otimalidade; falhas de entrada, inviabilidade ou interrupção geram erro explícito. O ciclo vermelho/verde de `B/public_tdd.py`, os resultados por política e o vínculo R01–R04 estão em `evidence.json`. O arquivo `model.json` resume a estrutura auditável do MILP.
