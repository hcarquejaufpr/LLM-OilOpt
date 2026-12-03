# Formulação MILP exata do problema público P2

Fonte única: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). O parâmetro de execução é `epsilon_FWIT = ε`. O modelo maximiza `FOPT`.

## Variáveis e funções

Para cada poço (i), (q_i) é a vazão solicitada, (d_i) é o déficit, (c_i) é o déficit truncado e (r_i=q_i-c_i) é a vazão realizada. (q_1=79.5), os outros (q_i) pertencem exatamente aos intervalos públicos e (sum_iq_i\le636). Definimos

\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_i r_i,\quad Z=(R-600)/20,\quad a_i=(r_i-80)/20.
\]

Os déficits são exatamente as expressões em `layer1_deficit_models`: intercepto mais os termos indicados em (Q,o_i,\operatorname{PWL}_{Q2}(Q),\operatorname{PWL}_{own2}(o_3)). Um termo ausente vale zero. Cada `PWL` usa **os nós e valores publicados**, com interpolação linear entre nós consecutivos. O sufixo `2` identifica uma tabela; não significa que o modelo a substitui por uma função quadrática.

A segunda camada é

\[
FOPT=\beta_0+\sum_{i=1}^{8}\beta_i a_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\qquad FWIT=\gamma_0+\gamma_Z Z.
\]

Todos os coeficientes vêm diretamente do JSON. As únicas restrições substantivas são os domínios de (q), a capacidade solicitada, (r_i=q_i-\operatorname{clip}(d_i,0,q_i)) e (FWIT\le ε). `WBHP` não entra no modelo.

## Grafo exato da interpolação

Para cada tabela com nós (x_0<\cdots<x_n) e valores (v_0,\ldots,v_n), há binários (y_j) e coordenadas contínuas (t_j), (j=0,\ldots,n-1):

\[
\sum_j y_j=1,\quad 0\le t_j\le y_j,\quad
x=\sum_j[x_jy_j+(x_{j+1}-x_j)t_j],\quad
v=\sum_j[v_jy_j+(v_{j+1}-v_j)t_j].
\]

Assim, um único segmento é ativo, e o par ((x,v)) pertence exatamente ao grafo da interpolação pública, inclusive nos nós. Não há extrapolação. Os domínios públicos implicam (Q\in[-8.95,1.8]) e (o_3\in[-1.025,3.0125]). Os limites auxiliares públicos de (r_i) validam que (Z) está dentro dos nós extremos da tabela `Z2`. Esses limites não são impostos a (r_i) ou (Z) como restrições adicionais.

## Grafo exato do truncamento

Para (i\in\{1,3,6,7,8\}), sejam (L_i,U_i) os `deficit_bounds` públicos e (b_i\in\{0,1\}). O modelo usa

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le\max(0,U_i)b_i,\quad
c_i\le d_i+\max(0,-L_i)(1-b_i),\quad r_i=q_i-c_i.
\]

Logo, (b_i=0\Rightarrow c_i=0,d_i\le0) e (b_i=1\Rightarrow c_i=d_i,d_i\ge0). Para os poços 2, 4 e 5, o déficit é identicamente zero e (r_i=q_i). Todos os limites superiores públicos (U_i) são menores que os respectivos mínimos de (q_i); portanto (\max(d_i,0)\le q_i) em todo ponto admissível e (c_i=\operatorname{clip}(d_i,0,q_i)) exatamente. Os `deficit_bounds` só fornecem constantes Big M válidas; não são restrições independentes sobre (d_i). Os `realized_bounds` só verificam a cobertura da tabela `Z2`; não são restrições sobre (r_i).

## Otimização e saída

O objetivo linear é maximizar a variável (FOPT) com as igualdades acima e (FWIT\le ε). `solve.py` monta esse MILP com SciPy/HiGHS. A saída inclui valores solicitados e realizados, (R,FOPT,FWIT), o gap informado pelo solver e `regimes` (1 se o ramo de déficit positivo foi selecionado; 0 caso contrário). Uma avaliação separada das fórmulas públicas calcula os resíduos em `verification`. Em inviabilidade ou erro, os campos numéricos são `null`, e o status informa o resultado experimental.

`model.json` serializa variáveis, objetivo e linhas esparsas do MILP; `null` em limites significa infinito. A última linha, `epsilon_FWIT`, tem limite superior parametrizado por (ε). `evidence.json` contém as cinco execuções dos valores públicos e uma execução inviável.
