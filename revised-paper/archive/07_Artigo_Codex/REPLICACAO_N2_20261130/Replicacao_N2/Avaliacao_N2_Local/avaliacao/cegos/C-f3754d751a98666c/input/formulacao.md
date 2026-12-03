# Formulação MILP do problema P2 público v3

## Variáveis e conjunto viável

Para cada poço $i$, $q_i$ é a vazão solicitada e $r_i$ a realizada. Fixa-se $q_1=79{,}5$; os demais $q_i$ respeitam exatamente os intervalos do JSON público. Impõem-se $\sum_i q_i\leq636$ e $FWIT\leq\epsilon_{FWIT}$. O objetivo é maximizar FOPT. Não há restrição WBHP.

A extensão experimental pública também é aplicada. Para $i\in\{6,7,8\}$, $y_i\in\{0,1\}$,

\[
q_i\leq90+(\bar q_i-90)y_i,\qquad
q_i\geq\underline q_i+(90-\underline q_i)y_i,
\]

\[
q_6+q_7+q_8\leq300,\qquad y_6+y_7+y_8\leq2.
\]

Assim, $y_i=0\Rightarrow q_i\leq90$ e $y_i=1\Rightarrow q_i\geq90$. Ambas as classificações são possíveis em $q_i=90$, como exigido.

## Interpolação linear exata

Para cada uma das três tabelas públicas (`own2_INJECT3`, `Q2`, `Z2`), com nós $(x_j,v_j)$, usa-se uma variável binária $b_j$ e uma variável contínua $t_j$ por segmento consecutivo:

\[
\sum_j b_j=1,\quad 0\leq t_j\leq b_j,\quad
x=\sum_j[x_j b_j+(x_{j+1}-x_j)t_j],\quad
v=\sum_j[v_j b_j+(v_{j+1}-v_j)t_j].
\]

Essa igualdade representa exatamente o gráfico da interpolação publicada, inclusive nos nós, e impede extrapolação. Os nomes `own2_INJECT3`, `Q2` e `Z2` são rótulos das tabelas PWL; nenhuma função quadrática substitui seus valores tabulados.

Definem-se $Q=(\sum_iq_i-600)/20$, $own_3=(q_3-80)/20$, $Z=(\sum_ir_i-600)/20$. Os déficits $d_i$ são igualdades afins com os coeficientes públicos e os valores interpolados de `own2_INJECT3` e `Q2`. Para modelos de déficit vazios, $d_i=0$ e $r_i=q_i$.

## Clip exato

O JSON fornece limites auxiliares $L_i\leq d_i\leq U_i$, usados **somente** na derivação de constantes Big-M. Em cada poço com déficit não vazio, $U_i<\underline q_i$. Logo, para todo ponto do domínio original, $\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)$; o ramo superior do clip é matematicamente impossível, sem adicionar restrição ao déficit ou à vazão realizada.

Com $c_i=\max(d_i,0)$, $z_i\in\{0,1\}$, $L_i<0<U_i$, a representação é:

\[
c_i\geq0,\quad c_i\geq d_i,\quad
c_i\leq U_i z_i,\quad
c_i\leq d_i-L_i(1-z_i),\quad r_i=q_i-c_i.
\]

No código, os limites publicados recebem margem $10^{-7}$ apenas como proteção contra arredondamento decimal. Eles não são impostos como restrições separadas a $d_i$ ou $r_i$. `realized_bounds` não são usados como limites de variáveis.

## Saídas e garantia

FOPT e FWIT são igualdades com os coeficientes públicos de camada 2. `R` é $\sum_i r_i$. O script usa `scipy.optimize.milp` com HiGHS, informa o gap retornado pelo solver e recalcula $r_i$, FOPT e FWIT diretamente das funções públicas para conferir a solução. `optimal` certifica o ótimo global **do MILP formulado** até as tolerâncias do solver; não representa ótimo físico do reservatório.

Interface: `python3 solve.py --epsilon VALUE --output FILE`. Saídas inviáveis ou erros conservam os campos obrigatórios com valor nulo e registram o status; erros não são descartados da evidência experimental.
