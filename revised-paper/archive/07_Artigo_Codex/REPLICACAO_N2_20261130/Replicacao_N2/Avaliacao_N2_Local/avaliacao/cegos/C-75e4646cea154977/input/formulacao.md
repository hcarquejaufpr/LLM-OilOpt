# Formulação MILP pública P2

## Dados e variáveis

Todos os coeficientes, domínios e nós são lidos de `shared/problema_p2_public.json`. Os poços são (i=1,\ldots,8). (q_i) é a vazão solicitada, (d_i) o déficit, (t_i) a parcela cortada, (r_i) a vazão realizada, (R=\sum_i r_i). A vazão (q_1=79{,}5) é fixa; os demais (q_i) têm os domínios públicos. Define-se

\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
Z=(R-600)/20,\quad u_i=(r_i-80)/20.
\]

Impõe-se (\sum_iq_i\le636). Cada (d_i) é exatamente a expressão pública da primeira camada: intercepto, termos lineares em (o_i,Q), e, somente para INJECT3, os termos `own2_INJECT3` e `Q2` interpolados. Para modelos vazios, (d_i=0) e (r_i=q_i).

## Interpolação linear exata

Para cada tabela pública (f) com nós ((x_j,v_j)), em cada intervalo (j=0,\ldots,n-2), criam-se (s_j\in\{0,1\}) e (0\le\theta_j\le s_j). O grafo é

\[
\sum_j s_j=1,\qquad
x=\sum_j[x_js_j+(x_{j+1}-x_j)\theta_j],\qquad
f(x)=\sum_j[v_js_j+(v_{j+1}-v_j)\theta_j].
\]

Assim, um único segmento fica ativo, incluindo ambos os extremos. A formulação usa os valores publicados diretamente, não calcula quadrados nem extrapola. É aplicada a `own2_INJECT3`, `Q2` e `Z2`.

## Recorte exato do déficit

O dado público fornece limites conservadores \(L_i\le d_i\le U_i\), apenas para construir Big-M. Para todos os cinco modelos não vazios, \(U_i<\min q_i\) no domínio público, inclusive com margem numérica de \(10^{-6}\). Logo, em todo ponto factível, \(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\). Não se acrescentam limites de déficit ou de vazão realizada como restrições independentes.

Com binária (b_i), (L'_i=L_i-10^{-6}\) e (U'_i=U_i+10^{-6}\), as restrições são

\[
t_i\ge0,\quad t_i\ge d_i,\quad t_i\le U'_ib_i,\quad
t_i\le d_i-L'_i(1-b_i),\quad r_i=q_i-t_i.
\]

Se (b_i=0), então (t_i=0) e (d_i\le0). Se (b_i=1), então (t_i=d_i\ge0). Na igualdade (d_i=0), ambos os ramos são válidos e produzem o mesmo (r_i). A variável (r_i\ge0) expressa a própria definição de vazão realizada; os limites auxiliares `realized_bounds` não são impostos.

## Objetivo e restrição parametrizada

As equações da segunda camada são mantidas:

\[
\mathrm{FOPT}=\beta_0+\sum_{i=1}^8\beta_i u_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\qquad \mathrm{FWIT}=\gamma_0+\gamma_ZZ.
\]

Maximiza-se FOPT sujeito a \(\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}\). Na chamada `python3 solve.py --epsilon VALUE --output FILE`, `VALUE` é um número finito. A função objetivo é escalada por (10^{-5}\) internamente, sem mudar o ótimo. O solucionador é HiGHS via `scipy.optimize.milp`, com meta de gap relativo (10^{-9}\). `solver_gap` é o gap relativo reportado pelo solucionador, não uma afirmação sobre o reservatório físico. A saída é escrita somente após estado ótimo e conferência independente das funções públicas no ponto retornado.

## Extensão experimental pública

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}), limiar (T=90\), limite inferior de domínio \(l_i\) e superior \(h_i\), impõem-se

\[
q_i\le T+(h_i-T)y_i,\qquad q_i\ge l_i+(T-l_i)y_i,
\qquad \sum_{i=6}^8y_i\le2,\qquad \sum_{i=6}^8q_i\le300.
\]

Na igualdade (q_i=T\), ambas as escolhas binárias são permitidas, como na semântica pública. A saída inclui `regimes` para esses três poços. Esta extensão é matemática e experimental; nenhuma restrição WBHP ou validação OPM é inserida.

## Alcance

A formulação preserva o conjunto factível matemático publicado e a interpolação linear dos nós fornecidos. Um gap zero certifica o MILP formulado com tolerâncias numéricas do solver; não certifica ótimo físico global.
