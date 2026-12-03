# Formulação MILP do problema público P2 v3

Fonte única de parâmetros: `shared/problema_p2_public.json`. O programa lê esse arquivo a cada execução e maximiza FOPT para o valor fornecido em `--epsilon`.

## Variáveis e conjunto viável

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. Impõem-se (q_1=79{,}5), os intervalos públicos dos demais (q_i), (sum_i q_i\le636), e (FWIT\le\epsilon_{FWIT}). Definem-se por igualdades (Q=(sum_iq_i-600)/20), (Z=(sum_ir_i-600)/20) e (R=sum_i r_i). Não há restrição de WBHP.

Os modelos públicos da primeira camada definem (d_i). Para INJECT3, os termos `own2` e `Q2` são valores das interpolações lineares públicas; `own` e `Q` continuam sendo os argumentos lineares normalizados. Para os poços com modelo vazio, (d_i=0) e (r_i=q_i).

## Grafo exato das interpolações

Para cada função tabulada com nós ((x_j,v_j)), introduzem-se (b_j\in\{0,1\}) e (t_j\in[0,1]) para cada intervalo consecutivo. As equações são

\[
\sum_j b_j=1,\qquad 0\le t_j\le b_j,\qquad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\qquad
v=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Isso reproduz exatamente a interpolação linear, inclusive nos nós, sem extrapolação. A construção é usada para `own2_INJECT3`, `Q2` e `Z2`. Nenhum termo tabulado é substituído por quadrática.

## Clip exato

Os limites públicos auxiliares de déficit satisfazem (U_i<\min q_i) nos cinco modelos não vazios. Portanto, em todo ponto viável, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)); o limite superior do clip nunca é ativado. Esta é uma simplificação algébrica comprovada pelos limites fornecidos, sem restringir (d_i). Para (L_i\le d_i\le U_i), usam-se (c_i\ge0), (y_i\in\{0,1\}) e

\[
c_i\ge d_i,\quad c_i\le d_i-L_i(1-y_i),\quad c_i\le U_i y_i,\quad r_i=q_i-c_i.
\]

Essas desigualdades impõem (c_i=\max(d_i,0)). `deficit_bounds` fornece apenas constantes Big-M válidas. `realized_bounds` não é imposto. Ambos preservam o conjunto viável declarado no arquivo público.

## Objetivo, parâmetro e extensão experimental

Maximiza-se exatamente a expressão pública `layer2.FOPT`: intercepto, soma dos coeficientes de \((r_i-80)/20\), e coeficiente de `Z2` vezes a interpolação em (Z). A restrição parametrizada usa a expressão pública (FWIT=\alpha+\beta Z\): (\beta Z\le\epsilon_{FWIT}-\alpha). O intercepto e as constantes do objetivo são omitidos somente da função objetivo enviada ao solver, pois não mudam o argmax; são recolocados na saída.

Quando `experimental_extension` existe, para cada poço do grupo cria-se (g_i\in\{0,1\}). Com limite de domínio ([l_i,u_i]) e limiar (T=90), impõem-se (q_i\le T+(u_i-T)g_i) e (q_i\ge l_i+(T-l_i)g_i). Assim, ambos os regimes aceitam igualdade em 90. Também se impõem \(\sum g_i\le2\) e \(\sum_{i\in grupo}q_i\le300\). Essas são as únicas restrições experimentais acrescidas, conforme o enunciado público.

HiGHS resolve o MILP por `scipy.optimize.milp`. `solver_gap` é o gap relativo informado pelo solver; `status=optimal` só é emitido quando HiGHS retorna término ótimo. Os valores numéricos da solução estão sujeitos às tolerâncias de ponto flutuante do solver.
