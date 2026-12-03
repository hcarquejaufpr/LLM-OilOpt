# Formulação MILP exata do problema P2 público

Fonte: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). O parâmetro é `epsilon_FWIT`. Todas as taxas e coeficientes são os do arquivo público; `horizon_days` é metadado e não multiplica as funções fornecidas.

## Variáveis e domínio

Para cada poço (i), (q_i) é a taxa solicitada e (r_i) a realizada. Fixamos (q_1=79.5) e usamos os intervalos de `decision_variables.domains` para (q_2,\ldots,q_8). Impomos a capacidade solicitada (\sum_i q_i\le636). Definimos

\[
Q=(\sum_iq_i-600)/20,\quad o_3=(q_3-80)/20,\quad R=\sum_i r_i,\quad Z=(R-600)/20.
\]

## Interpolação linear exata

Para cada uma das funções públicas `own2_INJECT3`, `Q2` e `Z2`, sejam ((x_j,v_j)) os nós consecutivos do JSON. Em cada segmento (j), usamos (s_j\in\{0,1\}) e (0\le t_j\le s_j):

\[
\sum_js_j=1,\quad x=\sum_j[x_js_j+(x_{j+1}-x_j)t_j],\quad
P(x)=\sum_j[v_js_j+(v_{j+1}-v_j)t_j].
\]

A binária seleciona um segmento e (t_j) representa sua fração. Nos nós, ambos os segmentos adjacentes produzem o mesmo valor. Não há extrapolação. Os nomes `own2` e `Q2` identificam tabelas de interpolação; seus valores não são substituídos por quadrados algébricos.

## Déficits e realização

Cada déficit (d_i) usa exatamente os termos presentes em `layer1_deficit_models`. `own` significa ((q_i-80)/20), `Q` é a expressão acima, e `own2` e `Q2` usam as interpolações. Os modelos vazios têm (d_i=0) e (r_i=q_i).

Para os cinco modelos não vazios, definimos (c_i=\max(0,d_i)) com binária (b_i), usando (L_i,U_i) de `deficit_bounds` somente como constantes Big-M:

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i b_i,\quad
c_i\le d_i-L_i(1-b_i),\quad b_i\in\{0,1\}.
\]

Então (r_i=q_i-c_i). Em cada poço ativo, (U_i) é estritamente menor que o menor (q_i) do domínio. Assim (d_i<q_i) em todo ponto admissível e (\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)). Os `deficit_bounds` não são restrições independentes sobre (d_i); `realized_bounds` tampouco são restrições.

## Funções de saída e objetivo

\[
\mathrm{FOPT}=501555.5938340376+\sum_{i=1}^{8}\beta_i(r_i-80)/20
-167.73716538798362\,P_{Z2}(Z),
\]

onde (\beta_i) são os coeficientes `r1` a `r8` de `layer2.FOPT`. Definimos

\[
\mathrm{FWIT}=2159936.0100392425+71980.73309472566\,Z.
\]

Maximizamos `FOPT` sujeito a `FWIT <= epsilon_FWIT`.

## Extensão experimental

Para (i\in\{6,7,8\}), a binária (y_i) vale zero na faixa (q_i\le90) e um na faixa (q_i\ge90). Com limites de domínio (l_i,u_i):

\[
q_i\le90+(u_i-90)y_i,\quad q_i\ge l_i+(90-l_i)y_i.
\]

A igualdade (q_i=90) admite ambos os valores. Também impomos (\sum_{i=6}^8y_i\le2) e (q_6+q_7+q_8\le300). `regimes` relata esses três valores. WBHP é somente de validação externa e não integra o MILP.

## Implementação

`solve.py` monta o MILP e chama SciPy/HiGHS. `model.json` contém as variáveis, objetivo e todas as linhas; a linha `epsilon_FWIT` usa um marcador de parâmetro substituído por `--epsilon`. `evidence.json` registra as execuções e verificações diretas das equações. A representação matemática é exata; a solução numérica segue tolerâncias de ponto flutuante.
