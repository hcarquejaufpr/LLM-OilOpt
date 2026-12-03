# Formulação MILP exata do problema P2 público

Fonte única: `shared/problema_p2_public.json`, esquema `p2-public-problem-v3-semantic-closed`. A extensão experimental presente no arquivo é aplicada. Não há validação física nesta entrega.

## Variáveis e conjunto viável

Para cada poço $i$, $q_i$ é a vazão solicitada e $r_i$ a realizada. Os domínios de $q_i$ são exatamente os publicados; $q_1=79{,}5$. Também se impõe (sum_iq_i\le636). Definimos

\[
Q=(\sum_iq_i-600)/20,\qquad Z=(\sum_ir_i-600)/20,
\qquad o_i=(q_i-80)/20,\qquad v_i=(r_i-80)/20.
\]

As funções PWL `own2_INJECT3`, `Q2` e `Z2` são as interpolações lineares consecutivas dos nós e valores publicados. Para qualquer uma delas, com nós $x_j$ e valores $f_j$, são introduzidos (s_j\in\{0,1\}) e (t_j\in[0,1]), um par para cada segmento $j$:

\[
\sum_js_j=1,\quad 0\le t_j\le s_j,\quad
x=\sum_j[x_js_j+(x_{j+1}-x_j)t_j],\quad
f(x)=\sum_j[f_js_j+(f_{j+1}-f_j)t_j].
\]

Isto descreve exatamente o gráfico interpolado, inclusive nos nós compartilhados, sem extrapolação. Os valores publicados das tabelas são usados literalmente; nenhum termo PWL é substituído por uma função quadrática.

O déficit $d_i$ é a expressão de `layer1_deficit_models` com (o_i,Q,\operatorname{PWL}_{own2}(o_3),\operatorname{PWL}_{Q2}(Q)), aplicando somente os coeficientes existentes para cada poço. Para modelos vazios, $d_i=0$ e $r_i=q_i$. Para os demais, (c_i=\operatorname{clip}(d_i,0,q_i)) e $r_i=q_i-c_i$.

O limite superior publicado de cada déficit é estritamente menor que a menor vazão solicitada do poço correspondente. Logo, em todo o domínio, (\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)). Esta é uma simplificação **provada pelos limites auxiliares**, não uma nova restrição. Com (L_i,U_i) obtidos dos limites publicados, expandidos em $10^{-8}$ para fora apenas para acomodar o arredondamento decimal, e (b_i\in\{0,1\}), a linearização é

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le U_i b_i,\quad
c_i\le d_i-L_i(1-b_i),\quad r_i=q_i-c_i.
\]

Não são acrescentadas restrições explícitas (L_i\le d_i\le U_i) nem limites publicados sobre $r_i$. Os limites de déficit servem apenas para as constantes Big-M. A equivalência da linearização depende da validade desses limites, afirmada no arquivo público.

## Objetivo e restrição ε

Com os coeficientes publicados,

\[
\max FOPT=\beta_0+\sum_{i=1}^8\beta_i v_i+
\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\qquad FWIT=\gamma_0+\gamma_ZZ\le\epsilon_{FWIT}.
\]

Como (\gamma_Z>0), o código passa ao solver a restrição equivalente (Z\le(\epsilon_{FWIT}-\gamma_0)/\gamma_Z), melhor condicionada. A função objetivo é escalada por uma constante positiva e tem sinal invertido para o minimizador MILP; a solução ótima não muda. `FOPT` e `FWIT` na saída são recalculados diretamente das fórmulas públicas.

## Extensão experimental

Para (i\in\{6,7,8\}), a binária $y_i$ indica o regime alto. Com limites originais (\ell_i,u_i):

\[
q_i\le90+(u_i-90)y_i,\qquad
q_i\ge\ell_i+(90-\ell_i)y_i,\qquad
\sum_{i=6}^8y_i\le2,\qquad
q_6+q_7+q_8\le300.
\]

Em $q_i=90$, ambos os regimes são válidos. São restrições matemáticas experimentais expressas no arquivo público. WBHP de 420 bar permanece apenas validação externa; não há restrição WBHP no MILP.

## Execução

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com status, ε, vazões solicitadas e realizadas, (R=\sum_i r_i), FOPT, FWIT, gap relativo informado pelo HiGHS e, quando há solução, os regimes. Estados inviáveis são resultados experimentais e mantêm os campos numéricos nulos.
