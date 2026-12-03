# Formulação MILP exata do problema público P2

## Conjunto viável e objetivo

Seja (I=\{1,\ldots,8\}), com (q_i) a vazão solicitada. Fixamos (q_1=79{,}5), usamos exatamente os intervalos de `decision_variables.domains` para (q_2,\ldots,q_8), e impomos (\sum_i q_i\le636). Definimos

\[
 Q=(\sum_iq_i-600)/20,\qquad o_i=(q_i-80)/20.
\]

Os déficits (d_i) são as expressões de `layer1_deficit_models`, com os coeficientes públicos e os valores interpolados (P_{o^2}(o_3)) e (P_{Q^2}(Q)) em `INJECT3`. As chaves ausentes têm coeficiente zero. A vazão realizada é

\[
 c_i=\operatorname{clip}(d_i,0,q_i),\qquad r_i=q_i-c_i,\qquad
 R=\sum_i r_i,\qquad Z=(R-600)/20.
\]

Com os coeficientes públicos, definimos

\[
 \mathrm{FOPT}=a_0+\sum_{i=1}^{8}a_i(r_i-80)/20+a_ZP_{Z^2}(Z),
 \qquad \mathrm{FWIT}=b_0+b_ZZ.
\]

O MILP maximiza FOPT sujeito a (\mathrm{FWIT}\le\epsilon_{\rm FWIT}). A interface `--epsilon` determina esse limite. WBHP não integra o conjunto viável. `deficit_bounds` e `realized_bounds` não são restrições de viabilidade.

## Grafo exato das três interpolações

Para cada tabela pública com nós (x_0<\cdots<x_n) e valores (v_0,\ldots,v_n), criamos (\lambda_j\in[0,1]), (s_k\in\{0,1\}) para (k=0,\ldots,n-1), e o valor (y). Impomos

\[
 \sum_j\lambda_j=1,\quad \sum_ks_k=1,\quad
 x=\sum_jx_j\lambda_j,\quad y=\sum_jv_j\lambda_j,
\]
\[
 \lambda_0\le s_0,\quad \lambda_n\le s_{n-1},\quad
 \lambda_j\le s_{j-1}+s_j\quad(1\le j<n).
\]

Apenas os dois extremos do segmento ativo podem receber peso. Assim, (y) é exatamente a interpolação linear entre nós consecutivos, inclusive nos nós; não há aproximação quadrática nem extrapolação. Aplicamos essa construção a `own2_INJECT3`, `Q2` e `Z2`.

## Recorte exato do déficit

Os limites superiores públicos de todos os déficits são menores que os limites inferiores correspondentes de (q_i). Portanto (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)) em todo o domínio público. Para cada déficit potencialmente variável, usamos (L_i=\texttt{deficit_bounds}[i][0]-10^{-6}), (U_i=\texttt{deficit_bounds}[i][1]+10^{-6}), uma variável binária (z_i), e

\[
 c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i z_i,\quad
 c_i\le d_i-L_i(1-z_i).
\]

Se (z_i=0), então (c_i=0) e (d_i\le0); se (z_i=1), então (c_i=d_i\ge0). Os limites públicos são usados apenas para calcular constantes Big-M válidas, com folga para arredondamento, e nunca são adicionados como linhas de limite de (d_i). Para os modelos vazios, (d_i=c_i=0).

## Extensão experimental condicional

Se o JSON público contiver `experimental_extension`, para cada poço indicado criamos (y_i\in\{0,1\}) com (q_i\le t+(u_i-t)y_i) e (q_i\ge\ell_i+(t-\ell_i)y_i), onde (t) é `regime_threshold` e ([\ell_i,u_i]) é o domínio público. Adicionamos os limites de cardinalidade e capacidade de grupo fornecidos pela extensão. A saída inclui `regimes`. Sem essa chave, nenhuma dessas linhas ou variáveis é criada.

## Implementação e artefato

`solve.py` constrói o sistema linear e chama SciPy `milp` com HiGHS local. `model.json` contém todas as 166 variáveis, as 119 linhas lineares e o coeficiente da função objetivo do caso público atual; o limite superior da linha 118 é o parâmetro simbólico `epsilon_FWIT`. Limites `null` significam ausência de limite. Há 60 variáveis binárias. O `solver_gap` da saída é o limite relativo de otimalidade reportado por HiGHS. Os cálculos e a representação usam os números decimais publicados como valores de ponto flutuante.
