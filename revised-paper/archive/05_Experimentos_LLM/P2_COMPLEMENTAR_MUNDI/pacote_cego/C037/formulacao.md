# Formulação MILP exata do problema público P2

Fonte: `shared/problema_p2_public.json` (schema `p2-public-problem-v3-semantic-closed`). Os coeficientes, nós e ordenadas vêm desse arquivo; `solve.py` os lê a cada execução. A instância linear expandida para P4 está em `model.json`. Para outro epsilon, somente o lado direito da restrição `epsilon_FWIT` muda.

## Variáveis e objetivo

Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit, (c_i) o déficit limitado e (r_i=q_i-c_i) a vazão realizada. (q_1=79.5); os outros (q_i) pertencem aos intervalos públicos. Impõe-se (sum_i q_i\le636). As características são

\[
 Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
 Z=(\sum_ir_i-600)/20,\quad a_i=(r_i-80)/20.
\]

Os déficits seguem exatamente os modelos públicos: intercepto e termos lineares em (o_i,Q), mais, para INJECT3, os termos `own2` vezes a interpolação pública em (o_3) e `Q2` vezes a interpolação pública em (Q). Modelos vazios têm (d_i=0). A equação pública é (c_i=\min(\max(d_i,0),q_i)).

O objetivo é maximizar

\[
FOPT=\alpha+\sum_{i=1}^8\beta_i a_i+\beta_{Z2}\,PWL_{Z2}(Z),
\]

com os coeficientes públicos. Também (FWIT=\gamma+\delta Z\) e (FWIT\le\epsilon_{FWIT}\). O solucionador minimiza (-FOPT/1000), transformação positiva que preserva os ótimos. A restrição epsilon é implementada como (Z\le(\epsilon_{FWIT}-\gamma)/\delta\), pois (\delta>0\), e a variável `FWIT` mantém a equação original.

## Interpolação linear exata

Para cada tabela pública, com nós (x_j) e ordenadas (v_j), há uma binária (b_j) e uma fração contínua (t_j) por segmento (j). As restrições são

\[
\sum_jb_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
v=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Assim, um único segmento está ativo, e (v) é precisamente a interpolação linear nesse segmento, inclusive nos nós. As tabelas `own2_INJECT3`, `Q2` e `Z2` são usadas sem extrapolação. Seus domínios são cobertos pelos nós públicos para toda a região factível. Nenhuma função PWL é trocada por uma função quadrática.

## Clipping exato

Para cada déficit não vazio, os limites públicos válidos (L_i\le d_i\le U_i) servem **somente** para escolher constantes Big-M. Com binária (p_i), são impostas

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_ip_i,\quad
c_i\le d_i-L_i(1-p_i).
\]

Logo (c_i=\max(d_i,0)). Para todos os poços modelados, (U_i<\min q_i) pelos dados públicos; portanto (\max(d_i,0)<q_i) e esta expressão é exatamente (\min(\max(d_i,0),q_i)). Para modelos vazios, (r_i=q_i). `deficit_bounds` e `realized_bounds` não são acrescentados como restrições de factibilidade. Os limites de variável usados para (r_i), (0\le r_i\le\max q_i), são consequências da própria definição de clipping. WBHP não entra no MILP.

## Extensão experimental pública

Para (i\in\{6,7,8\}), há binária (y_i). Com limites públicos (l_i,u_i) e limiar (T=90):

\[
q_i\le T+(u_i-T)y_i,\quad q_i\ge l_i+(T-l_i)y_i,
\quad\sum_{i=6}^8y_i\le2,\quad\sum_{i=6}^8q_i\le300.
\]

Quando (y_i=0), (q_i\le90); quando (y_i=1), (q_i\ge90). Ambas as escolhas são possíveis em (q_i=90). Todos os domínios originais continuam válidos. A saída inclui `regimes` para esses poços.

## Execução e resultados

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT` e `solver_gap`; na extensão experimental, também `regimes`. O gap vem diretamente de `scipy.optimize.milp`/HiGHS. Quando não há ponto, as grandezas de solução são `null` e o status indica o resultado do solucionador. Os testes públicos exercitam os cinco epsilons e verificam as equações no ponto retornado.
