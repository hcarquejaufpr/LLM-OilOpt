# Formulação MILP exata para P2 público v3

Fonte única: `shared/problema_p2_public.json`. O horizonte de 3600 dias é metadado; as equações públicas já definem FOPT e FWIT, sem multiplicação adicional. `epsilon_FWIT` é o parâmetro de entrada.

## Variáveis e domínio

Para cada poço \(i\in\{1,\ldots,8\}\), \(q_i\) é a vazão solicitada e \(r_i\) a realizada. \(q_1=79.5\); para \(i=2,\ldots,8\), \(q_i\) pertence exatamente ao intervalo publicado. A única restrição agregada sobre solicitações é \(\sum_i q_i\le636\). Defina

\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_i r_i,\quad Z=(R-600)/20,\quad t_i=(r_i-80)/20.
\]

## Interpolação linear por partes

Para cada uma das funções públicas `own2_INJECT3`, `Q2` e `Z2`, sejam \((x_j,v_j)\), \(j=0,\ldots,n-1\), os nós e valores publicados. Os argumentos são, respectivamente, \(o_3\), \(Q\) e \(Z\). Introduza \(\lambda_j\in[0,1]\), \(s_j\in\{0,1\}\) para \(j=0,\ldots,n-2\), e o valor \(y\). Impõe-se

\[
\sum_j\lambda_j=1,\quad \sum_{j=0}^{n-2}s_j=1,\quad
x=\sum_jx_j\lambda_j,\quad y=\sum_jv_j\lambda_j,
\]
\[
\lambda_j\le s_{j-1}+s_j,\qquad s_{-1}=s_{n-1}=0.
\]

Somente dois nós de um mesmo segmento podem ter peso positivo. Isso representa exatamente \(y=\operatorname{PWL}(x)\) entre nós, inclusive nas quebras. Os nós públicos definem o domínio; não há extrapolação nem substituição pelos quadráticos \(x^2\). Denote os valores por \(u_3=\operatorname{PWL}_{own2}(o_3)\), \(v_Q=\operatorname{PWL}_{Q2}(Q)\) e \(v_Z=\operatorname{PWL}_{Z2}(Z)\).

## Déficit e vazão realizada

Os déficits são exatamente as expressões de `layer1_deficit_models`: cada intercepto e coeficiente de `own`, `Q`, `own2` e `Q2` multiplica a característica correspondente. Para os poços 2, 4 e 5, o déficit é zero. Para os demais, introduza \(d_i\), \(c_i\ge0\) e \(b_i\in\{0,1\}\), com \(L_i,U_i\) iguais aos limites auxiliares de `deficit_bounds`:

\[
c_i\ge d_i,\quad c_i\le d_i-L_i(1-b_i),\quad
c_i\le U_i b_i,\quad r_i=q_i-c_i.
\]

Se \(b_i=0\), \(c_i=0\) e \(d_i\le0\); se \(b_i=1\), \(c_i=d_i\) e \(d_i\ge0\). Logo \(c_i=\max(0,d_i)\). Em todos os poços modelados, \(U_i<\min q_i\), portanto \(\max(0,d_i)=\operatorname{clip}(d_i,0,q_i)\) em todo o domínio público. Os limites auxiliares servem exclusivamente como constantes Big-M válidas; não são impostos como limites adicionais de \(d_i\) ou \(r_i\). Nos poços sem déficit, \(r_i=q_i\). \(b_i=1\) indica déficit positivo; em \(d_i=0\), ambos os valores binários são equivalentes.

## Métricas e objetivo

Com os coeficientes numéricos publicados em `layer2`, o MILP impõe

\[
\mathrm{FOPT}=\beta_0+\sum_{i=1}^{8}\beta_i t_i+\beta_{Z2}v_Z,
\qquad
\mathrm{FWIT}=\gamma_0+\gamma_Z Z,
\]
\[
\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}},\qquad
\max\ \mathrm{FOPT}.
\]

Não há restrição de WBHP: seu papel público é validação física externa. `realized_bounds` não aparece como restrição. `model.json` contém variáveis, limites de domínio, coeficientes de objetivo e linhas da matriz MILP. A linha do limite FWIT tem lado direito simbólico `epsilon_FWIT`, preenchido pela interface de execução.

## Execução

`python3 solve.py --epsilon VALUE --output FILE`

Requer SciPy com `scipy.optimize.milp` e HiGHS. A saída JSON inclui `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap`; com solução, inclui `regimes` para todos os poços. O status `optimal` reflete a tolerância relativa de gap do solver (`1e-9`); a formulação MILP representa exatamente as funções lineares por partes fornecidas.
