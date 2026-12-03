# Formulação MILP pública P2

Fonte exclusiva dos dados: `shared/problema_p2_public.json`. O parâmetro de cada execução é `epsilon_FWIT`. O modelo maximiza FOPT. Todas as igualdades abaixo usam os coeficientes e nós numéricos do JSON público, sem substituir as interpolações por parábolas.

## Domínio e conjunto viável

Para cada poço $i$, $q_i$ é a vazão solicitada. $q_1=79.5$, e $q_2,\ldots,q_8$ pertencem aos intervalos em `decision_variables.domains`. Impõe-se $\sum_i q_i\le636$. Defina $Q=(\sum_iq_i-600)/20$ e $o_i=(q_i-80)/20$.

O déficit $d_i$ é a expressão afim em $o_i,Q$ de `layer1_deficit_models`. Para INJECT3, ela também contém $0.17884392421295806\,\operatorname{PWL}_{own2}(o_3)$ e $0.019654062343378798\,\operatorname{PWL}_{Q2}(Q)$, exatamente como especificado. Chame $h_i=\operatorname{clip}(d_i,0,q_i)$ e $r_i=q_i-h_i$. $R=\sum_i r_i$, $Z=(R-600)/20$.

O modelo impõe

\[
\begin{aligned}
FOPT &= c_0+\sum_{i=1}^8c_i(r_i-80)/20+c_{Z2}\operatorname{PWL}_{Z2}(Z),\\
FWIT &= a_0+a_Z Z,\\
FWIT &\le \epsilon_{FWIT},\\
\max\quad &FOPT.
\end{aligned}
\]

Os coeficientes $c$ e $a$ vêm de `layer2`. Não há restrição de WBHP. Os intervalos auxiliares de déficit e de vazão realizada não entram no conjunto viável.

## Interpolação linear exata

Para cada tabela $T$ com nós $(x_j,v_j)$, seja $b_j\in\{0,1\}$ o segmento ativo e $t_j\in[0,1]$ sua fração, para $j=0,\ldots,n-2$:

\[
\sum_j b_j=1,\qquad 0\le t_j\le b_j,\qquad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\qquad
T(x)=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Essa é a união exata dos segmentos fechados da tabela. Nós compartilhados podem ter duas representações binárias, mas o mesmo valor interpolado. Não há extrapolação. A construção é aplicada separadamente a `own2_INJECT3`, `Q2` e `Z2`.

## Clipping exato

Os limites auxiliares publicados $L_i,U_i$ são válidos em todo o domínio original. Para cada poço com déficit não nulo, $U_i<\min q_i$; logo o ramo $d_i>q_i$ é matematicamente inalcançável e $\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)$. Para $d_i\equiv0$, $h_i=0$. Para os demais, com $z_i\in\{0,1\}$:

\[
h_i\ge0,\quad h_i\ge d_i,\quad
h_i\le (U_i+10^{-5})z_i,\quad
h_i\le d_i-(L_i-10^{-5})(1-z_i).
\]

As margens apenas arredondam os Big-M para fora. Estas desigualdades representam exatamente $h_i=\max(d_i,0)$ para os limites publicados; elas não impõem $L_i\le d_i\le U_i$ como restrições independentes. `realized_bounds` não é usado no MILP.

## Extensão experimental pública

Para $i\in\{6,7,8\}$, $y_i\in\{0,1\}$. Com limites originais $\ell_i,u_i$ e limiar 90:

\[
q_i\le90+(u_i-90)y_i,\qquad
q_i\ge\ell_i+(90-\ell_i)y_i,\qquad
\sum_{i=6}^8y_i\le2,\qquad
q_6+q_7+q_8\le300.
\]

Assim, $y_i=0\Rightarrow q_i\le90$ e $y_i=1\Rightarrow q_i\ge90$. A igualdade $q_i=90$ admite ambos os regimes. O programa emite os três valores binários em `regimes`.

## Implementação e resultado

`solve.py` constrói este MILP em `scipy.optimize.milp` (HiGHS), com objetivo de minimização `-FOPT` e tolerância relativa solicitada de $10^{-9}$. `solver_gap` é o gap relativo informado pelo solver para o MILP formulado, não uma medida de validação física. O JSON de saída contém as variáveis e valores calculados; em caso inviável, contém status e mensagem, com código de saída 1. `model.json` registra a estrutura parametrizada e `evidence.json` registra a verificação pública.
