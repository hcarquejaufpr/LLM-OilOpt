# Formulação MILP do problema público P2 v3

Fonte única: `shared/problema_p2_public.json`. A implementação usa somente os números desse arquivo. O horizonte de 3.600 dias identifica o surrogate público; não multiplica FOPT ou FWIT novamente.

## Variáveis e definições

Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit e (r_i) a vazão realizada. (q_1=79,5); os demais domínios são os intervalos públicos. (sum_i q_i\le636). As variáveis normalizadas são

\[
Q=(\sum_i q_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_i r_i,\quad Z=(R-600)/20.
\]

Os déficits preservam literalmente os coeficientes públicos (coeficientes ausentes são zero):

\[
d_i=a_i+b_i^Q Q+b_i^o o_i+b_i^{o2}P_{o2}(o_3)+b_i^{Q2}P_{Q2}(Q).
\]

(P_{o2},P_{Q2},P_{Z2}) são **interpolantes lineares** dos pares de nós e valores publicados. O nome `Q2` ou `Z2` não significa elevar ao quadrado na otimização. A camada de saída é

\[
\mathrm{FOPT}=a_F+\sum_{i=1}^8\beta_i(r_i-80)/20+\beta_{Z2}P_{Z2}(Z),
\qquad \mathrm{FWIT}=a_W+\beta_Z Z.
\]

Maximiza-se FOPT sob (\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}).

## Grafos PWL exatos

Para cada função com nós ((x_j,v_j)), há pesos contínuos (\lambda_j\ge0) e binárias (s_k) para os intervalos consecutivos. Impõe-se

\[
\sum_j\lambda_j=1,\quad \sum_k s_k=1,\quad
x=\sum_jx_j\lambda_j,\quad P(x)=\sum_jv_j\lambda_j,
\quad \lambda_j\le s_{j-1}+s_j,
\]

omitindo segmentos inexistentes nas extremidades. Assim, apenas os dois nós de um segmento selecionado podem receber peso. Isso representa o grafo completo da interpolação, inclusive os nós de junção, sem extrapolação. Nenhuma função foi substituída pela parábola amostrada.

## Clipping exato

O arquivo define (r_i=q_i-\operatorname{clip}(d_i,0,q_i)). Para cada poço com déficit não nulo, seu limite superior público (U_i) é estritamente menor que o limite inferior do domínio de (q_i). Logo, em todo o domínio original, (d_i<q_i) e (\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)). Com (c_i=\max(0,d_i)), binária (b_i), limites válidos (L_i\le d_i\le U_i) e (L_i<0<U_i), usam-se

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le U_i b_i,\quad c_i\le d_i-L_i(1-b_i),\quad r_i=q_i-c_i.
\]

Uma margem numérica de (10^{-7}) amplia (L_i,U_i) antes de formar os coeficientes Big-M. Esses limites são usados **apenas** nos coeficientes da disjunção; não há restrições independentes sobre déficit ou vazão realizada. Nos poços com modelo de déficit vazio, (d_i=0,r_i=q_i). Em (d_i=0), ambos os valores da binária são admitidos, preservando o mesmo grafo de (r_i).

## Extensão experimental pública

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}). Se (l_i,u_i) são os limites públicos de (q_i), o limiar (t=90) é representado por

\[
q_i\le t+(u_i-t)y_i,\qquad
q_i\ge l_i+(t-l_i)y_i.
\]

Portanto (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90); ambos são possíveis em igualdade. Também se impõem (y_6+y_7+y_8\le2) e (q_6+q_7+q_8\le300). Os domínios originais permanecem. Essas restrições são a extensão matemática explícita do JSON público e não uma validação física.

## Execução e escopo

`python3 solve.py --epsilon VALUE --output FILE` grava o resultado JSON e exporta `model.json` com todas as variáveis, limites e linhas do MILP da última execução. `solver_gap` é o gap relativo informado pelo HiGHS via SciPy; `status=optimal` refere-se ao MILP formulado. Os números de saída são reavaliados diretamente das funções públicas após a solução. WBHP de 420 bar permanece validação externa; não há restrição WBHP nem chamada ao OPM. Inviabilidade e erros de execução são resultados registrados, sem política substituta.
