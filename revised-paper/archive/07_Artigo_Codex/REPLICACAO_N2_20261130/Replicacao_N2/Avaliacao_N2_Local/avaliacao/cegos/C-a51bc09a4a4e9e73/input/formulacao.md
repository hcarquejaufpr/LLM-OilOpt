# Formulação MILP exata do problema público P2 v3

Fonte única: `shared/problema_p2_public.json`. A implementação inclui a extensão experimental de regimes. As taxas são expressas nas unidades do arquivo público; o horizonte de 3600 dias já está incorporado aos modelos fornecidos e não é multiplicado novamente.

## Variáveis e conjunto viável

Para cada poço (i), (q_i) é a taxa solicitada, (d_i) o déficit e (r_i) a taxa realizada. Impõem-se (q_1=79.5), os sete domínios públicos e (sum_i q_i\le636). Definem-se

\[
Q=(\sum_iq_i-600)/20,\qquad o_i=(q_i-80)/20,
\]
\[
d_1=1.1713666838726333+0.595529655325077Q,
\]
\[
d_2=d_4=d_5=0,
\]
\[
d_3=-0.015303143431095477+0.19911165548663023o_3
-0.006664634656562543Q
+0.17884392421295806\operatorname{PWL}_{own2}(o_3)
+0.019654062343378798\operatorname{PWL}_{Q2}(Q),
\]
\[
d_6=1.237674360935837+2.0895406180704765o_6+0.1880912450856571Q,
\]
\[
d_7=0.5982398897849602+1.3233182936757202o_7-0.012674986258828236Q,
\]
\[
d_8=1.6365876680135958+2.450483665840999o_8+0.15031172964269102Q.
\]

Para todos os poços, (r_i=q_i-\operatorname{clip}(d_i,0,q_i)). Os três PWL acima e abaixo usam exatamente os nós e valores públicos, com interpolação linear consecutiva e sem extrapolação. Nenhum termo PWL é substituído por uma função quadrática.

Definem-se (Z=(\sum_i r_i-600)/20) e (h_i=(r_i-80)/20). As equações de FOPT e FWIT usam os coeficientes públicos integralmente:

\[
\begin{aligned}
FOPT={}&501555.5938340376-14719.837617462217h_1
+235.1707114443161h_2+1599.6347095184774h_3\\
&+318.9085949158334h_4+570.0842702497193h_5
+1606.473270241966h_6\\
&+1703.0746679149643h_7+1783.656679566027h_8
-167.73716538798362\operatorname{PWL}_{Z2}(Z),\\
FWIT={}&2159936.0100392425+71980.73309472566Z.
\end{aligned}
\]

Maximiza-se FOPT sujeito a (FWIT\le\epsilon_{FWIT}).

## Extensão experimental

Para (i\in\{6,7,8\}), a variável binária (y_i) indica regime alto. Com domínio público ([l_i,u_i]), são impostas

\[
q_i\le90+(u_i-90)y_i,\qquad
q_i\ge l_i+(90-l_i)y_i.
\]

Assim, (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90); ambos são possíveis quando (q_i=90). Também se impõem (y_6+y_7+y_8\le2) e (q_6+q_7+q_8\le300). Estas restrições são matemáticas experimentais, sem interpretação de validação física.

## Linearizações exatas

Para uma PWL com nós (x_k), valores (v_k) e segmentos (k=0,\ldots,n-2), usam-se binárias (s_k) e frações (t_k):

\[
\sum_k s_k=1,\quad 0\le t_k\le s_k,\quad
x=\sum_k[x_ks_k+(x_{k+1}-x_k)t_k],\quad
v=\sum_k[v_ks_k+(v_{k+1}-v_k)t_k].
\]

Essa formulação representa exatamente o gráfico de interpolação, inclusive nós compartilhados. O domínio dos argumentos fica coberto pelos nós públicos; nenhum limite auxiliar é imposto como restrição adicional.

Os limites públicos de déficit ([L_i,U_i]) são válidos em todo o domínio e satisfazem (L_i<0<U_i<\min q_i) nos cinco poços com déficit. Portanto, em todo ponto originalmente viável, (\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)). Com binária (b_i) e (c_i=\max(0,d_i)), usa-se

\[
c_i\ge d_i,\quad c_i\ge0,\quad
c_i\le d_i-L_i(1-b_i),\quad c_i\le U_i b_i,\quad
r_i=q_i-c_i.
\]

Os limites de déficit servem exclusivamente para os Big-M dessa equivalência; não são adicionados como bounds de (d_i). Os `realized_bounds` não são impostos. WBHP = 420 bar permanece validação física externa e não integra o MILP.

## Execução

`python3 solve.py --epsilon VALUE --output FILE`

O script requer Python 3, NumPy e SciPy com HiGHS MILP. `status=OPTIMAL` significa ótimo do MILP formulado até a tolerância numérica indicada por `solver_gap`; não constitui ótimo físico global do reservatório. Em inviabilidade, os campos de solução são `null`.
