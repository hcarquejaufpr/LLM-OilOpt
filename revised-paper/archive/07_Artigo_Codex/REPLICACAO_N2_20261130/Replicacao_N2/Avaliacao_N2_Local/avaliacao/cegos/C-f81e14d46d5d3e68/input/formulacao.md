# Formulação MILP pública P2

Fonte única de parâmetros: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). O modelo maximiza **FOPT do surrogate público**, sujeito a `FWIT <= epsilon_FWIT`. Não inclui WBHP nem validação física.

## Variáveis e conjunto viável

Para cada poço (i=1,…,8), (q_i) é vazão solicitada e (r_i) a vazão realizada modelada. (q_1=79.5); os demais (q_i) usam exatamente os intervalos públicos. Impõe-se (∑_iq_i\le636). Definem-se (Q=(∑_iq_i-600)/20), (o_i=(q_i-80)/20), (R=∑_ir_i) e (Z=(R-600)/20).

A extensão experimental pública introduz (y_i\in\{0,1\}) para `INJECT6`, `INJECT7` e `INJECT8`. Com (L_i,U_i) dos domínios públicos e limiar (T=90):

\[
q_i\le T+(U_i-T)y_i,\qquad q_i\ge L_i+(T-L_i)y_i.
\]

Assim, (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90); em (q_i=90), ambos são possíveis. Também se impõem (∑ y_i\le2) e (q_6+q_7+q_8\le300). Esses vínculos são matemáticos e experimentais, sem interpretação física nova.

## Interpolação linear exata

Cada função tabulada (g(x)), para `own2_INJECT3`, `Q2` e `Z2`, usa exatamente os nós e valores públicos, sem extrapolação. Para cada segmento (j) entre nós consecutivos ((x_j,v_j)) e ((x_{j+1},v_{j+1})), há (b_j\in\{0,1\}) e (0\le t_j\le b_j):

\[
∑_j b_j=1,\quad
x=∑_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
g(x)=∑_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Isso representa a **interpolação por segmentos**, inclusive os nós compartilhados. Os valores tabulados não são substituídos por (x^2). Os intervalos dos argumentos são cobertos pelos nós públicos; o próprio grafo de interpolação impede extrapolação.

## Déficit e clipping

O déficit de cada poço é exatamente o modelo de primeira camada público: (d_i=a_i+b_i o_i+c_i Q), com coeficientes ausentes iguais a zero. Para `INJECT3`, somam-se (e_3g_{own2}(o_3)+f_3g_{Q2}(Q)), conforme os coeficientes públicos. Os demais modelos vazios têm (d_i=0).

A semântica publicada é (r_i=q_i-\operatorname{clip}(d_i,0,q_i)). Em todos os poços, a cota superior pública de (d_i) é menor que o limite inferior público de (q_i). Logo (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)) em todo o conjunto viável. Para (t_i=\max(d_i,0)), usa-se (z_i\in\{0,1\}), (M_i^+=\max(0,U_i^d)+10^{-6}) e (M_i^-=\max(0,-L_i^d)+10^{-6}):

\[
t_i\ge0,\quad t_i\ge d_i,\quad
t_i\le M_i^+z_i,\quad
t_i\le d_i+M_i^-(1-z_i),\quad r_i=q_i-t_i.
\]

As `deficit_bounds` entram **somente nos valores de Big M**; `realized_bounds` não são aplicadas. Nenhuma cota auxiliar é adicionada como restrição de viabilidade sobre (d_i) ou (r_i). A margem numérica amplia Big M, sem cortar pontos. A validade das cotas auxiliares é fornecida pela especificação pública.

## Segunda camada e objetivo

Com (g_{Z2}(Z)) definido pelo grafo tabulado:

\[
FOPT=\alpha+\sum_{i=1}^8\beta_i(r_i-80)/20+\beta_{Z2}g_{Z2}(Z),
\qquad FWIT=\gamma+\delta Z.
\]

Todos os coeficientes vêm de `layer2` público. Para o parâmetro fornecido na CLI, impõe-se (FWIT\le\epsilon_{FWIT}) e maximiza-se (FOPT). O `solver_gap` é o gap MIP relatado pelo HiGHS via SciPy. Um gap nulo certifica o MILP formulado dentro das tolerâncias numéricas do solver, sem alegação sobre ótimo físico global.

## Interface e implementação

`python3 solve.py --epsilon VALUE --output FILE` lê apenas o JSON público e grava `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, quando a extensão experimental existe, `regimes`. `model.json` descreve a codificação e a ligação com a fonte pública; `evidence.json` registra requisitos e testes. A representação algébrica é MILP exata; resultados em ponto flutuante obedecem às tolerâncias do solver.
