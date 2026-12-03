# Formulação MILP do problema público P2

Fonte única: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). Os coeficientes, nós, valores, domínios e limites operacionais são lidos desse arquivo em tempo de execução. O solver usado é HiGHS por `scipy.optimize.milp`.

## Variáveis e domínio

Para cada poço (i=1,\ldots,8), (q_i) é a vazão solicitada, (d_i) o déficit e (r_i) a vazão realizada. (q_1=79{,}5); os demais (q_i) têm exatamente os intervalos de `decision_variables.domains`. Impõe-se somente (\sum_i q_i\le636), além das restrições descritas abaixo. Definimos

\[
Q=(\sum_i q_i-600)/20,\quad u_i=(q_i-80)/20,\quad
R=\sum_i r_i,\quad Z=(R-600)/20,\quad v_i=(r_i-80)/20.
\]

## Interpolação exata

Para cada tabela pública (f) com nós (x_j) e valores (a_j), criamos uma binária (b_j) e uma fração contínua (t_j) por segmento (j=0,\ldots,n-2):

\[
\sum_j b_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
f(x)=\sum_j[a_jb_j+(a_{j+1}-a_j)t_j].
\]

Isso reproduz o gráfico de interpolação linear entre nós adjacentes, inclusive nos nós compartilhados. Não há extrapolação nem substituição por função quadrática. A construção é aplicada a `own2_INJECT3` em (u_3), `Q2` em (Q) e `Z2` em (Z).

## Duas camadas

O déficit de cada poço é a expressão afim de `layer1_deficit_models`; termos ausentes valem zero. Para `INJECT3`, os termos `own2` e `Q2` multiplicam as saídas das duas tabelas correspondentes. Em todos os poços,

\[
r_i=q_i-\min\{\max\{d_i,0\},q_i\}.
\]

Essa igualdade é representada pela união exata de três casos, selecionados por três binárias cuja soma é um: (0) (d_i\le0,\ r_i=q_i); (1) (0\le d_i\le q_i,\ r_i=q_i-d_i); (2) (d_i\ge q_i,\ r_i=0). As implicações são linearizadas por Big-M. Cada M é calculado a partir dos intervalos públicos de (q_i), `deficit_bounds` e `realized_bounds`; a implementação não impõe estes dois últimos como limites adicionais de (d_i) ou (r_i). Uma margem numérica de (10^{-7}) é acrescentada aos M.

Com (c) igual aos coeficientes públicos de `layer2`,

\[
\mathrm{FOPT}=c_0+\sum_{i=1}^8 c_i v_i+c_{Z2}\operatorname{PWL}_{Z2}(Z),\qquad
\mathrm{FWIT}=a_0+a_Z Z.
\]

Maximiza-se FOPT sujeito a (\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}), fornecido na linha de comando. O gap informado é o gap relativo do HiGHS para este MILP. Gap zero certifica o MILP formulado dentro das tolerâncias do solver, não o reservatório físico.

## Extensão experimental pública

O JSON contém `experimental_extension`. Para (i\in\{6,7,8\}), uma binária (y_i) indica regime: (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90). Ambos são permitidos em (q_i=90). Usando o domínio original ([L_i,U_i]), as linhas são (q_i\le90+(U_i-90)y_i) e (q_i\ge L_i+(90-L_i)y_i). Também se impõem (\sum y_i\le2) e (q_6+q_7+q_8\le300). Esses limites são matemáticos experimentais. WBHP=420 bar permanece validação física externa e não entra no MILP.

## Interface

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, quando a extensão está presente, `regimes`. Em inviabilidade ou erro de solver, o arquivo registra `status` e a mensagem; métricas de uma solução inexistente não são fabricadas.
