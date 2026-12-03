# Formulação MILP exata do problema P2 público

## Dados e domínio

A fonte única dos parâmetros é `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). Seja (q_i) a vazão solicitada. Fixamos (q_1=79{,}5), usamos os intervalos publicados para (q_2,ldots,q_8) e impomos (sum_i q_i\le636). Definimos (Q=(\sum_iq_i-600)/20) e (o_i=(q_i-80)/20).

As três funções tabuladas são interpoladas **linearmente entre nós consecutivos**. Denotamos seus resultados por (P_o(o_3)), (P_Q(Q)) e (P_Z(Z)). Assim, os déficits são exatamente os modelos `layer1_deficit_models` publicados, com `own2` igual a (P_o(o_3)) e `Q2` igual a (P_Q(Q)). Os campos vazios correspondem a (d_i=0).

## Grafo da interpolação

Para qualquer tabela ((x_j,v_j)_{j=0}^{n}), criamos uma binária (s_j) e pesos contínuos (a_j,b_j\ge0) para cada segmento (j=0,ldots,n-1):

\[
\sum_j s_j=1,\qquad a_j+b_j=s_j,\qquad
x=\sum_j(x_j a_j+x_{j+1}b_j),\qquad
y=\sum_j(v_j a_j+v_{j+1}b_j).
\]

Logo ((x,y)) pertence a exatamente um segmento do grafo. Os nós adjacentes partilham o mesmo valor, e não há extrapolação. Em particular, `own2`, `Q2` e `Z2` **não** são substituídos por quadrados.

## Clipping e realização

Os limites auxiliares publicados garantem (d_i\le U_i<\min q_i) para cada poço com déficit não nulo; para os demais, (d_i=0). Portanto, em todo ponto do domínio original,

\[
\operatorname{clip}(d_i,0,q_i)=\max(0,d_i).
\]

Esta identidade elimina apenas o ramo superior impossível do clipping; ela não restringe o conjunto viável. Seja (t_i=\max(0,d_i)). Para os cinco poços com déficit não nulo, usamos (z_i\in\{0,1\}), (M_i^- =\max(0,-L_i)) e (M_i^+=\max(0,U_i)), onde ([L_i,U_i]) são os limites auxiliares publicados:

\[
t_i\ge0,\quad t_i\ge d_i,\quad
t_i\le d_i+M_i^-(1-z_i),\quad
t_i\le M_i^+z_i.
\]

Para os outros poços, (t_i=0). Em todos os casos, (r_i=q_i-t_i). Os limites de déficit são usados **somente** nos valores de Big-M; os limites de realização não são impostos. O valor de (z_i) em (d_i=0) pode ser 0 ou 1; a solução devolve o valor escolhido pelo solver.

## Camada 2 e otimização

Definimos (R=\sum_i r_i), (Z=(R-600)/20), (u_i=(r_i-80)/20). Com os coeficientes públicos,

\[
\mathrm{FOPT}=\beta_0+\sum_i\beta_i u_i+\beta_{Z2}P_Z(Z),\qquad
\mathrm{FWIT}=\gamma_0+\gamma_Z Z.
\]

O MILP maximiza `FOPT` sujeito a `FWIT <= epsilon_FWIT`. Não há restrição WBHP, nem restrições adicionais sobre déficit ou realização. Todos os vínculos auxiliares acima descrevem apenas os grafos das funções definidas no enunciado.

## Execução e evidência

Execute `python3 solve.py --epsilon VALUE --output FILE`. O script usa SciPy/HiGHS. O arquivo de saída contém `status`, `epsilon_FWIT`, os mapas `requested` e `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, quando existe solução, `regimes`. `R` é a soma das vazões realizadas. `solver_gap` é o gap relativo de MILP reportado pelo solver. Se não houver solução, os campos numéricos e os mapas são `null`.

`model.json` registra a especificação e as constantes Big-M; `evidence.json` registra os resultados de todas as políticas públicas e resíduos de uma avaliação independente das equações. A declaração de otimalidade depende da tolerância numérica do HiGHS, não de aritmética racional exata.
