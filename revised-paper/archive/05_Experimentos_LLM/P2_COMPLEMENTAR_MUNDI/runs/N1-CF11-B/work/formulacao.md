# Formulação MILP exata do problema público P2

## Dados, variáveis e conjunto viável

Todos os números, nós e valores vêm de `shared/problema_p2_public.json`. Seja (W=\{1,\ldots,8\}), com (q_i) solicitado, (d_i) déficit, (t_i) déficit aplicado e (r_i) realizado. Fixa-se (q_1=79.5); para os outros poços, (q_i\in[\underline q_i,\overline q_i]) conforme `decision_variables.domains`. Impõe-se somente (\sum_iq_i\le636), as definições funcionais abaixo, e (FWIT\le\epsilon_{FWIT}). Maximiza-se (FOPT).

Defina (Q=(\sum_iq_i-600)/20), (a_i=(q_i-80)/20), (R=\sum_ir_i), (Z=(R-600)/20) e (u_i=(r_i-80)/20). Os modelos públicos de déficit são

\[
 d_i=\alpha_i+\beta_i a_i+\gamma_iQ
       +\delta_i P_{own2}(a_i)+\eta_iP_{Q2}(Q),
\]

com coeficientes ausentes iguais a zero; só `INJECT3` tem os dois últimos termos. Os poços com modelo vazio têm (d_i=0) e (r_i=q_i). A função (P) em cada caso é a **interpolação linear** dos pares `nodes` e `values` publicados, sem extrapolação.

A definição pública (r_i=q_i-\operatorname{clip}(d_i,0,q_i)) é preservada. Os limites auxiliares publicados satisfazem (U_i<\underline q_i) em todos os poços com déficit não nulo. Logo, em todo ponto viável, (\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)). Para esses poços introduz-se (b_i\in\{0,1\}) e (t_i\ge0), com limites válidos (L_i\le d_i\le U_i) usados **somente** para escolher as constantes Big-M:

\[
 t_i\ge d_i,\qquad t_i\le U_i b_i,\qquad
 t_i\le d_i-L_i(1-b_i),\qquad r_i=q_i-t_i.
\]

No código, (L_i) e (U_i) recebem uma margem externa de (10^{-8}) para arredondamento decimal. Não se impõem `deficit_bounds` nem `realized_bounds` como restrições adicionais. Para (b_i=0), as desigualdades dão (t_i=0,d_i\le0); para (b_i=1), dão (t_i=d_i,d_i\ge0). Portanto a igualdade de clipping vale exatamente.

## Gráficos lineares por partes

Para cada função pública (P(x)) com nós (x_0<\cdots<x_n) e valores (v_j), usam-se (\lambda_j\ge0) e (s_k\in\{0,1\}), (k=0,\ldots,n-1):

\[
 \sum_j\lambda_j=1,\quad \sum_ks_k=1,\quad
 x=\sum_jx_j\lambda_j,\quad P(x)=\sum_jv_j\lambda_j,\quad
 \lambda_j\le s_{j-1}+s_j,
\]

omitindo índices inexistentes nas extremidades. Assim somente os dois nós de um segmento podem ter peso positivo. Esse é o gráfico exato da interpolação publicada, inclusive nos pontos de quebra; os valores de tabela **não** são substituídos por quadráticas. Os intervalos dos nós cobrem os argumentos permitidos pelo problema público: (a_3\in[-1.025,3.0125]), (Q\in[-8.95,1.8]) e (Z\) coberto pelos limites auxiliares de realização até a precisão decimal publicada. A escolha de segmento não cria uma decisão física adicional.

## Objetivo e parâmetro

Com (c) igual a `layer2.FOPT.coefficients` e (h) igual a `layer2.FWIT.coefficients`, as equações são

\[
 FOPT=c_0+\sum_{i=1}^8c_i u_i+c_{Z2}P_{Z2}(Z),\qquad
 FWIT=h_0+h_ZZ,
\]

\[
 \max FOPT\quad\text{sujeito a}\quad FWIT\le\epsilon_{FWIT}.
\]

`epsilon_FWIT` é recebido pela interface `python3 solve.py --epsilon VALUE --output FILE`. SciPy `milp`/HiGHS resolve o MILP. A saída recalcula os valores funcionais diretamente no ponto solicitado ótimo, com a mesma interpolação linear, e informa `solver_gap`. Uma instância inviável gera erro explícito do solver.

## Extensão experimental condicional

Se a chave pública `experimental_extension` estiver presente, cada poço indicado recebe (y_i\in\{0,1\}). Com limiar (T), acrescentam-se (q_i\le T+(\overline q_i-T)y_i) e (q_i\ge\underline q_i+(T-\underline q_i)y_i), além de (\sum_i y_i\le\texttt{max_high_regimes}) e (\sum_{i\in E}q_i\le\texttt{group_capacity}). A saída então inclui `regimes`. Esta chave não consta da instância pública atual.

`WBHP_limit_bar` é apenas validação física externa e não aparece no MILP.
