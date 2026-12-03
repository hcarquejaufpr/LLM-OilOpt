# Formulação MILP exata do problema P2 público

Fonte única: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). A implementação inclui a extensão matemática experimental de regimes, pois ela faz parte dos requisitos públicos. A variável `epsilon_FWIT` é um parâmetro da execução.

## Variáveis e funções

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. Impõe-se (q_1=79{,}5), os domínios públicos de (q_2,ldots,q_8) e (sum_i q_i\le636). Definem-se (Q=(\sum_iq_i-600)/20), (o_3=(q_3-80)/20) e (Z=(\sum_i r_i-600)/20). Os déficits (d_i) usam **exatamente** os coeficientes públicos: intercepto, termos lineares em (Q) e em ((q_i-80)/20), e, para (i=3), os valores interpolados das tabelas `own2_INJECT3` e `Q2`. Nos poços 2, 4 e 5, (d_i=0) e (r_i=q_i).

Cada tabela PWL é representada pelo seu gráfico de segmentos. Para os nós ((x_s,v_s)), há uma binária (b_s) e uma contínua (t_s) para cada segmento, com

\[
\sum_s b_s=1,\qquad 0\le t_s\le b_s,\qquad
x=\sum_s[x_sb_s+(x_{s+1}-x_s)t_s],\qquad
v=\sum_s[v_sb_s+(v_{s+1}-v_s)t_s].
\]

Isso admite os dois segmentos adjacentes em um nó compartilhado e reproduz a interpolação linear pública sem extrapolação. O intervalo dos nós cobre todos os argumentos viáveis: `own2_INJECT3` cobre o domínio de (q_3); `Q2` cobre ((421-600)/20=-8{,}95) até ((636-600)/20=1{,}8); `Z2` cobre o limite inferior auxiliar de (Z) (diferença de arredondamento inferior a (10^{-12})) e (Z\le1{,}8). Portanto a representação não corta uma solução viável do modelo original.

## Clipping e camada 2

Para cada déficit não nulo, os limites auxiliares públicos (L_i<0<U_i) satisfazem (U_i<\min q_i). Logo, em todo ponto do domínio, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). Introduzimos (c_i=\max(d_i,0)) e uma binária (h_i):

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i h_i,\quad
c_i\le d_i-L_i(1-h_i),\quad r_i=q_i-c_i.
\]

(L_i,U_i) são usados apenas como constantes Big-M; não há restrições separadas sobre (d_i) nem sobre (r_i) provenientes de `deficit_bounds` ou `realized_bounds`.

Com (R=\sum_i r_i), a função objetivo é a expressão pública `intercept + sum(beta_i*(r_i-80)/20) + beta_Z2*PWL_Z2(Z)`. A restrição é `intercept_FWIT + beta_Z*Z <= epsilon_FWIT`. Maximiza-se FOPT. `solver_gap` é o gap relativo informado pelo HiGHS para o objetivo MILP, sem arredondamento para zero.

## Regimes experimentais

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}) e, com limites públicos ([l_i,u_i]),

\[
q_i\le90+(u_i-90)y_i,\qquad
q_i\ge l_i+(90-l_i)y_i,\qquad
\sum_{i=6}^8 y_i\le2,\qquad q_6+q_7+q_8\le300.
\]

Em (q_i=90), ambos os valores binários são admissíveis. Todos os domínios originais permanecem. Essas restrições são somente a extensão matemática experimental descrita no arquivo público. O limite WBHP de 420 bar é validação física externa e não entra no MILP.

## Uso e verificação

`python3 solve.py --epsilon 1943993.810755 --output resultado.json`

O programa usa `scipy.optimize.milp` (HiGHS), escreve os campos exigidos e recompõe, independentemente das variáveis auxiliares do solver, as funções PWL, o clipping, FOPT e FWIT para verificar a solução. Resultados das cinco políticas públicas e de um caso inviável estão em `evidence.json`. Os certificados de otimalidade são numéricos dentro das tolerâncias do solver; "exato" aqui significa fidelidade da formulação MILP à função PWL e ao conjunto viável especificados, não aritmética racional exata.
