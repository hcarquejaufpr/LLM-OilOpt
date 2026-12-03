# Formulação MILP exata — problema P2 público v3

## Dados e variáveis

Os coeficientes, domínios e nós/valores são lidos literalmente de `shared/problema_p2_public.json`. A variável pedida é (q_i), com (q_1=79{,}5), os domínios públicos de (q_2,ldots,q_8), e (sum_i q_i\le636). Defina

\[
Q=(\sum_i q_i-600)/20,\qquad o_i=(q_i-80)/20.
\]

Cada déficit (d_i) é **a expressão da camada 1 do JSON**, com `own2` e `Q2` avaliados por interpolação linear nos nós públicos. Coeficientes ausentes valem zero. As variáveis realizadas obedecem exatamente a

\[
r_i=q_i-\operatorname{clip}(d_i,0,q_i).
\]

Os limites públicos válidos (d_i\le U_i) têm (U_i<\min q_i) para todos os poços com déficit não nulo. Portanto, em todo ponto do domínio, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). Para os poços 2, 4 e 5, (d_i=0) e (r_i=q_i).

## Interpolação linear exata

Para cada uma das três funções `own2_INJECT3`, `Q2` e `Z2`, sejam ((x_k,v_k)) seus nós e valores públicos, na ordem fornecida. Introduzimos pesos (\lambda_k\ge0) e binárias (s_j) para os segmentos consecutivos:

\[
\sum_k\lambda_k=1,\quad \sum_j s_j=1,\quad
x=\sum_k x_k\lambda_k,\quad y=\sum_k v_k\lambda_k,
\quad \lambda_k\le s_{k-1}+s_k,
\]

com (s_{-1}=s_{n-1}=0). Assim, apenas os dois extremos de um único segmento podem receber peso. A formulação descreve o gráfico interpolado, inclusive nos nós, sem extrapolação. Os argumentos são (o_3), (Q) e (Z=(\sum_i r_i-600)/20), respectivamente. **Nenhuma função interpolada é substituída por um quadrado.**

## Corte exato do déficit

Para cada poço com déficit não nulo, (t_i=\max(d_i,0)) e (b_i\in\{0,1\}). Tomando (L_i) e (U_i) dos limites auxiliares públicos, ampliados para fora em (10^{-7}) apenas para absorver arredondamento decimal, impomos

\[
t_i\ge0,\qquad t_i\ge d_i,\qquad
t_i\le U_i b_i,\qquad
t_i\le d_i-L_i(1-b_i),\qquad r_i=q_i-t_i.
\]

Se (b_i=0), resulta (t_i=0) e (d_i\le0); se (b_i=1), resulta (t_i=d_i\ge0). Logo a igualdade de corte é exata. Esses limites são usados **somente como coeficientes Big M**; não há restrições independentes sobre déficit ou realizado. Os `realized_bounds` também não são impostos. A variável `regimes` na saída é (b_i); para os poços de déficit identicamente zero, informa-se 0.

## Camada 2, objetivo e única restrição de política

\[
Z=(\sum_i r_i-600)/20,\quad f_i=(r_i-80)/20,
\]
\[
FOPT=501555.5938340376+\sum_{i=1}^{8}\beta_i f_i
-167.73716538798362\,\operatorname{PWL}_{Z2}(Z),
\]
\[
FWIT=2159936.0100392425+71980.73309472566 Z.
\]

Os oito (\beta_i) são exatamente os coeficientes `r1` a `r8` do JSON. Maximiza-se (FOPT) sujeito a (FWIT\le\epsilon_{FWIT}). Não há restrição de WBHP, nem outra condição além das definições e condições públicas acima.

## Implementação e verificações

`solve.py` monta a matriz MILP e resolve com SciPy/HiGHS. `model.json` contém a matriz esparsa completa, os limites, tipos de variáveis, coeficientes do objetivo e a linha cujo lado direito é o parâmetro `epsilon_FWIT`. O modelo tem 158 variáveis (60 binárias) e 111 linhas. A saída apresenta (R=\sum_i r_i), além de todos os campos solicitados.

Uso: `python3 solve.py --epsilon 1943993.810755 --output resultado.json`.

Antes de aceitar uma solução, o programa recalcula independentemente as três interpolações, todos os déficits e cortes, (FOPT), (FWIT), capacidade e limite de epsilon usando diretamente as funções públicas. `evidence.json` registra os cinco experimentos públicos, inclusive status e gap do resolvedor. Eventuais erros são gravados com status `error` e mensagem, sem serem omitidos.
