# Formulação MILP exata do problema P2 público

Fonte única: `shared/problema_p2_public.json` (esquema v3). O parâmetro de entrada é
\(\epsilon_{FWIT}\). O modelo maximiza \(FOPT\). Todas as constantes, inclusive os
valores tabulados de interpolação, são lidas diretamente desse JSON.

## Variáveis e conjunto viável

Para cada poço \(i\), \(q_i\) é a vazão solicitada, \(d_i\) o déficit,
\(c_i=\operatorname{clip}(d_i,0,q_i)\), e \(r_i=q_i-c_i\) a vazão realizada.
Impõem-se \(q_1=79{,}5\), os domínios publicados para \(q_2,\ldots,q_8\),
\(\sum_i q_i\le636\), e \(FWIT\le\epsilon_{FWIT}\). As definições de
\(d_i,FOPT,FWIT\) abaixo são igualdades. Não se impõem limites de déficit,
limites de vazão realizada nem WBHP como restrições adicionais.

Definem-se exatamente

\[
Q=(\sum_i q_i-600)/20,\quad o_3=(q_3-80)/20,\quad
Z=(\sum_i r_i-600)/20,\quad a_i=(r_i-80)/20.
\]

Cada déficit usa os coeficientes publicados de `layer1_deficit_models`. Em
particular, os termos `own2` e `Q2` significam os valores interpolados das
tabelas `own2_INJECT3` e `Q2`; não são quadrados calculados. Os modelos vazios
para INJECT2, INJECT4 e INJECT5 dão \(d_i=0\). As demais equações são

\[
\begin{aligned}
d_1&=b_1+\beta_{Q,1}Q,\\
d_3&=b_3+\beta_{o,3}o_3+\beta_{Q,3}Q
       +\beta_{o2,3}\operatorname{PWL}_{o2}(o_3)
       +\beta_{Q2,3}\operatorname{PWL}_{Q2}(Q),\\
d_6&=b_6+\beta_{o,6}(q_6-80)/20+\beta_{Q,6}Q,\\
d_7&=b_7+\beta_{o,7}(q_7-80)/20+\beta_{Q,7}Q,\\
d_8&=b_8+\beta_{o,8}(q_8-80)/20+\beta_{Q,8}Q.
\end{aligned}
\]

O segundo estágio é

\[
FOPT=b_F+\sum_{i=1}^8\beta_{r_i}a_i
       +\beta_{Z2}\operatorname{PWL}_{Z2}(Z),\qquad
FWIT=b_W+\beta_Z Z.
\]

## Interpolação linear sem extrapolação

Para cada tabela com nós \((x_k,v_k)\), \(k=0,\ldots,n\), criam-se binárias
\(s_k\), \(k=0,\ldots,n-1\), e frações contínuas \(t_k\). As restrições são

\[
\sum_{k=0}^{n-1}s_k=1,\quad 0\le t_k\le s_k,\quad
x=\sum_{k=0}^{n-1}[x_ks_k+(x_{k+1}-x_k)t_k],\quad
v=\sum_{k=0}^{n-1}[v_ks_k+(v_{k+1}-v_k)t_k].
\]

Isso representa exatamente a união dos segmentos fechados, com todos os nós
e sem extrapolação. Aplica-se separadamente a `own2_INJECT3`, `Q2` e `Z2`.
Os limites de \(Q,o_3,Z\) usados na implementação são exatamente os extremos
das respectivas tabelas; são implícitos nas definições e nos domínios
publicados, e não estreitam o conjunto viável.

## Clipping exato

Para cada poço com déficit não nulo, os limites auxiliares publicados
\(L_i\le d_i\le U_i\) certificam \(U_i<\min q_i\). Portanto, em todo o
conjunto viável original,
\(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\). Com binária \(b_i\),
\(c_i\) é modelado por

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le d_i-L_i(1-b_i),\quad c_i\le U_i b_i.
\]

Se \(b_i=0\), resulta \(c_i=0\); se \(b_i=1\), resulta \(c_i=d_i\).
Ambos os estados são permitidos em \(d_i=0\). Os limites \(L_i,U_i\) entram
somente como constantes Big-M; não são restrições sobre \(d_i\). O limite de
variável \(0\le c_i\le U_i\) é redundante pela mesma prova. Para os três
poços de déficit zero, fixa-se \(c_i=0\).

## Extensão experimental opcional

`--experimental` ativa exatamente as restrições de `experimental_extension`.
Para \(i\in\{6,7,8\}\), a binária \(y_i\) obedece, com os limites de domínio
publicados \(\ell_i,u_i\) e \(T=90\),

\[
q_i\le T+(u_i-T)y_i,\qquad
q_i\ge\ell_i+(T-\ell_i)y_i,\qquad
\sum_{i=6}^8 y_i\le2,\qquad \sum_{i=6}^8q_i\le300.
\]

Em \(q_i=90\), ambos os regimes são admissíveis. Esta extensão é apenas
matemática; a validação WBHP permanece externa.

## Execução e interpretação

`python3 solve.py --epsilon VALUE --output FILE` resolve o modelo base.
Adicione `--experimental` para a extensão. Requer Python 3, NumPy e SciPy
com HiGHS. `solver_gap` é o gap relativo reportado pelo solucionador;
`status=optimal` indica término com a tolerância relativa configurada de
\(10^{-9}\). Erros e inviabilidade são registrados em JSON, com campos de
solução nulos quando não há solução.
