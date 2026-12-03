# Formulação MILP exata do problema público P2

`solve.py` lê `shared/problema_p2_public.json` e maximiza FOPT para o valor passado em `--epsilon`. Todos os coeficientes, domínios e nós de interpolação vêm desse arquivo. A implementação usa `scipy.optimize.milp` (HiGHS).

## Variáveis e funções

Para cada poço (i), (q_i) é a vazão solicitada, (r_i) a realizada, e (d_i) o déficit. Define-se

\[
 Q=(\sum_i q_i-600)/20,\quad o_i=(q_i-80)/20,\quad
 R=\sum_i r_i,\quad Z=(R-600)/20,\quad v_i=(r_i-80)/20.
\]

Os déficits são exatamente as expressões em `layer1_deficit_models`: intercepto, termo em (o_i) e termo em (Q) quando presentes. Para INJECT3 acrescentam-se os termos `own2` vezes a interpolação pública em (o_3) e `Q2` vezes a interpolação pública em (Q). Modelos vazios dão (d_i=0). A realização é (r_i=q_i-\operatorname{clip}(d_i,0,q_i)).

Cada tabela PWL, inclusive `Z2`, usa o mesmo grafo exato. Para segmentos (j=0,\ldots,n-2), introduzem-se (b_j\in\{0,1\}) e (0\le t_j\le b_j), com (\sum_j b_j=1). Para o argumento (x) e valor (y),

\[
 x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\qquad
 y=\sum_j[y_jb_j+(y_{j+1}-y_j)t_j].
\]

Assim um único segmento é escolhido, a interpolação é linear entre os nós publicados e nenhum valor extrapolado é admitido. Os limites dos nós abrangem os argumentos no conjunto viável público; seu uso define o domínio da função publicada, sem criar uma restrição física adicional. Os valores da tabela são usados literalmente, sem substituição por quadráticas.

Para os cinco déficits não nulos, seja (a_i=\max(d_i,0)) e (h_i\in\{0,1\}). Com (L_i<0<U_i) obtidos apenas dos `deficit_bounds` publicados, ampliados em (10^{-6}) para tolerância decimal, impõem-se

\[
 a_i\ge0,\quad a_i\ge d_i,\quad
 a_i\le d_i-L_i(1-h_i),\quad a_i\le U_i h_i.
\]

Nenhum limite é imposto diretamente a (d_i). Em todos os poços, (U_i<\min q_i); portanto (a_i\le q_i) em todo ponto viável e (\operatorname{clip}(d_i,0,q_i)=a_i). Logo (r_i=q_i-a_i) reproduz a função de realização. Os `realized_bounds` também não são impostos como restrições.

## Conjunto viável e objetivo

Fixa-se (q_1=79.5), aplicam-se os domínios públicos de (q_2,\ldots,q_8), e (\sum_iq_i\le636). Os coeficientes publicados de `layer2` dão

\[
 \mathrm{FOPT}=c_0+\sum_{i=1}^8 c_i v_i+c_{Z2}\operatorname{PWL}_{Z2}(Z),\qquad
 \mathrm{FWIT}=w_0+w_Z Z.
\]

Maximiza-se FOPT sujeito a (\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}). O limite WBHP é somente uma validação externa e não entra no MILP.

Na extensão experimental, para (i\in\{6,7,8\}), (y_i\in\{0,1\}), (l_i,u_i) são os domínios públicos e (T=90):

\[
 q_i\le T+(u_i-T)y_i,\qquad
 q_i\ge l_i+(T-l_i)y_i,\qquad
 \sum_i y_i\le2,\qquad\sum_iq_i\le300.
\]

As duas escolhas de (y_i) permitem (q_i=90). Essas são exatamente as restrições experimentais publicadas. A saída inclui o mapeamento `regimes`.

## Execução e precisão

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, nesta versão experimental, `regimes`. `solver_gap` é o gap relativo reportado pelo HiGHS; a tolerância solicitada é (10^{-9}). As equações do MILP são exatas para os números decimais publicados; a solução numérica está sujeita às tolerâncias do solver. Em caso de inviabilidade, os campos de solução são `null` e `status` é `infeasible`.
