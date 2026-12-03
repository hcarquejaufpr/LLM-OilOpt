# Formulação MILP exata do problema público P2

## Domínio e características

Os poços são $i=1,\ldots,8$, na ordem INJECT1 a INJECT8. $q_i$ é a vazão solicitada, $d_i$ o déficit, $c_i$ o déficit cortado e $r_i$ a vazão realizada. Impõem-se $q_1=79.5$, os intervalos publicados de $q_2,\ldots,q_8$ e $\sum_i q_i\le636$. Defina

$$
Q=(\sum_i q_i-600)/20,\quad o_i=(q_i-80)/20,\quad
Z=(\sum_i r_i-600)/20,\quad a_i=(r_i-80)/20.
$$

Os campos deficit_bounds e realized_bounds não são restrições sobre $d_i$ ou $r_i$.

## Interpolação linear exata

Para cada tabela $f\in\{\mathrm{own2\_INJECT3},\mathrm{Q2},\mathrm{Z2}\}$, sejam $(x_j,v_j)$, $j=0,\ldots,n$, os nós e valores públicos. Introduza $0\le t_j\le x_{j+1}-x_j$ para $j=0,\ldots,n-1$, e binárias $b_j$ para $j=1,\ldots,n-1$:

$$
\begin{aligned}
x&=x_0+\sum_{j=0}^{n-1}t_j,\\
f(x)&=v_0+\sum_{j=0}^{n-1}\frac{v_{j+1}-v_j}{x_{j+1}-x_j}t_j,\\
t_j&\le(x_{j+1}-x_j)b_j &&(j\ge1),\\
t_{j-1}&\ge(x_j-x_{j-1})b_j &&(j\ge1).
\end{aligned}
$$

Um segmento só pode ser usado depois de preencher os anteriores. Essas equações representam exatamente a interpolação entre nós consecutivos, sem extrapolação nem substituição por quadráticas. Os nós cobrem o domínio possível dos respectivos argumentos.

## Déficit e realização

Cada $d_i$ segue layer1_deficit_models, usando $o_i,Q$ e, para INJECT3, os valores interpolados $\operatorname{PWL}_{own2}(o_3)$ e $\operatorname{PWL}_{Q2}(Q)$. Coeficientes ausentes são zero. Para os poços 2, 4 e 5, $d_i=0$ e $r_i=q_i$.

Para os outros poços, sejam $[L_i,U_i]$ os intervalos conservadores publicados para $d_i$, ampliados em $10^{-8}$ em cada ponta para tolerância decimal. Com binária $s_i$:

$$
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i s_i,\quad
c_i\le d_i-L_i(1-s_i),\quad r_i=q_i-c_i.
$$

Essas desigualdades dão $c_i=\max(0,d_i)$. Para cada poço com déficit, $U_i<\min q_i$, inclusive após a margem decimal. Portanto $\max(0,d_i)=\operatorname{clip}(d_i,0,q_i)$ em todo o domínio público. Os números $L_i,U_i$ servem apenas como constantes Big-M; não há limites adicionais sobre $d_i$.

## Funções finais e objetivo

Com os coeficientes públicos $\alpha,\beta_i,\gamma$ de FOPT e $\delta,\eta$ de FWIT, maximize

$$
FOPT=\alpha+\sum_{i=1}^{8}\beta_i a_i+
\gamma\operatorname{PWL}_{Z2}(Z)
$$

sujeito a $FWIT=\delta+\eta Z\le\epsilon_{FWIT}$. O solver minimiza o negativo da parte variável de $FOPT$; omitir a constante conserva exatamente os ótimos. Os valores de saída são calculados pelas funções públicas no ponto encontrado.

## Extensão experimental

Como experimental_extension consta no JSON público, para $i\in\{6,7,8\}$ há binária $y_i$. Com limites originais $l_i,u_i$ e limiar $T=90$:

$$
q_i\ge l_i+(T-l_i)y_i,\qquad q_i\le T+(u_i-T)y_i,
\qquad \sum_{i=6}^{8}y_i\le2,\qquad q_6+q_7+q_8\le300.
$$

Em $q_i=T$, ambos os valores de $y_i$ são permitidos. O limite WBHP é somente para validação externa e não aparece no MILP.

## Implementação

solve.py monta a matriz MILP com SciPy/HiGHS e recebe --epsilon VALUE --output FILE. model.json registra variáveis, linhas e coeficientes; a linha epsilon_FWIT tem limite superior simbólico epsilon_FWIT menos 2159936.0100392425. B/[PROVENANCE_MASKED].py verifica os cinco valores públicos de epsilon. evidence.json registra o ciclo vermelho/verde e o rastreio dos requisitos.
