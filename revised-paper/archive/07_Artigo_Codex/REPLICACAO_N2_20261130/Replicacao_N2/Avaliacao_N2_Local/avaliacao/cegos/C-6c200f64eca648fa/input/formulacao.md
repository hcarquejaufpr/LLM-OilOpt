# Formulação MILP exata do problema P2 público

Fonte única: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). O parâmetro de cada execução é `epsilon_FWIT`.

## Variáveis e restrições

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. Impõem-se (q_1=79,5), os domínios públicos de (q_2,ldots,q_8) e (sum_iq_i\le636). Definem-se (Q=(sum_iq_i-600)/20), (o_i=(q_i-80)/20), (Z=(sum_ir_i-600)/20) e (a_i=(r_i-80)/20).

O déficit (d_i) é exatamente a combinação linear dos coeficientes públicos `layer1_deficit_models`, usando (Q), (o_i), (P_{Q2}(Q)) e (P_{own2}(o_3)) conforme cada poço. Para modelos vazios, (d_i=0) e (r_i=q_i). Para os demais, (r_i=q_i-c_i), onde (c_i=\operatorname{clip}(d_i,0,q_i)). Os limites auxiliares públicos dão (U_i<\min q_i) para todos esses poços. Portanto, em todo ponto admissível, (c_i=\max(0,d_i)), sem alterar a função de clipping.

Para cada déficit não nulo, com limites auxiliares válidos (L_i\le d_i\le U_i), uma binária (s_i) e (c_i\ge0) satisfazem

\[
c_i\ge d_i,\qquad c_i\le U_i s_i,\qquad
c_i\le d_i-L_i(1-s_i),\qquad s_i\in\{0,1\}.
\]

Se (s_i=0), essas desigualdades dão (c_i=0,d_i\le0); se (s_i=1), dão (c_i=d_i,d_i\ge0). Os `deficit_bounds` servem somente para os coeficientes Big-M. Não há restrições adicionais (L_i\le d_i\le U_i) ou `realized_bounds` sobre (r_i).

Cada função PWL pública é o gráfico da interpolação linear dos nós fornecidos, sem extrapolação. Para o segmento (j), sejam (b_j\in\{0,1\}) e (0\le t_j\le b_j), com \(\sum_j b_j=1\). O argumento e o valor são

\[
x=\sum_j[x_j b_j+(x_{j+1}-x_j)t_j],\quad
P(x)=\sum_j[v_j b_j+(v_{j+1}-v_j)t_j].
\]

Essa construção é usada separadamente para `own2_INJECT3`, `Q2` e `Z2`. Nos nós compartilhados, qualquer segmento adjacente produz o mesmo valor. Nenhuma função PWL é substituída por quadrática.

Com os coeficientes públicos, (FOPT=\beta_0+\sum_i\beta_i a_i+\beta_{Z2}P_{Z2}(Z)) e (FWIT=\gamma_0+\gamma_Z Z). Maximiza-se (FOPT) sob (FWIT\le\epsilon_{FWIT}). A implementação escala objetivo e desigualdade de FWIT por constantes positivas, preservando ambos. (R=\sum_i r_i) é reportado.

## Extensão experimental pública

Para (i\in\{6,7,8\}), a binária (y_i) e o limiar (T=90) obedecem

\[
q_i\le T+(u_i-T)y_i,\qquad q_i\ge l_i+(T-l_i)y_i.
\]

Assim, (y_i=0\Rightarrow q_i\le90), (y_i=1\Rightarrow q_i\ge90); ambas as escolhas são permitidas em (q_i=90). Também valem (\sum_{i=6}^8y_i\le2) e (q_6+q_7+q_8\le300). Os domínios originais continuam válidos. Essas restrições são matemáticas experimentais, sem afirmação física.

WBHP de 420 bar permanece apenas validação física externa. Gap zero certifica o MILP formulado, não um ótimo físico global.

## Execução

`python3 solve.py --epsilon 1943993.810755 --output resultado.json`

Requer Python 3, NumPy e SciPy com `scipy.optimize.milp` (HiGHS). O arquivo de saída é escrito também para resultados inviáveis e erros de execução; nesses casos o processo retorna código 1. Os valores de FOPT e FWIT publicados no resultado são recalculados das funções públicas a partir de `requested`, e `max_realized_residual` compara esse cálculo com as variáveis do MILP.
