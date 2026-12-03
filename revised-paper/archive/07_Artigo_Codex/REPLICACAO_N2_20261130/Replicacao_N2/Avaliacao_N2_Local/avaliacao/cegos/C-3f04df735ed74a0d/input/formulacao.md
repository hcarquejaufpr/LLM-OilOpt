# Formulação MILP pública P2

Fonte única: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). O modelo maximiza FOPT para o parâmetro `epsilon_FWIT`. Todas as constantes numéricas são lidas desse arquivo em tempo de execução.

## Variáveis e conjunto viável

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. `INJECT1` tem (q_1=79.5); os outros (q_i) obedecem aos intervalos públicos. Impõem-se (sum_i q_i\le 636) e (FWIT\le\epsilon_{FWIT}). Definem-se

\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_ir_i,\quad Z=(R-600)/20,\quad x_i=(r_i-80)/20.
\]

Cada déficit (d_i) é a soma dos termos declarados em `layer1_deficit_models`: intercepto, coeficiente de (o_i), coeficiente de (Q) e, para `INJECT3`, coeficientes dos valores PWL `own2_INJECT3` e `Q2`. Coeficientes ausentes valem zero. A identidade física matemática exigida é (r_i=q_i-\min(\max(d_i,0),q_i)).

As cotas públicas de déficit certificam (d_i<q_i) em todos os poços: o maior limite superior é 5.889185, enquanto o menor (q_i) possível é 34.5. Assim o ramo (d_i\ge q_i) é impossível e a identidade exigida equivale exatamente a (r_i=q_i-\max(d_i,0)). Para déficits identicamente nulos, usa-se (r_i=q_i). Nos demais, com binária (a_i), limite inferior (L_i\le0) e superior (U_i\ge0) derivados de `deficit_bounds`, as seis desigualdades são:

\[
d_i\le U_i a_i,\quad d_i\ge L_i(1-a_i),\quad
r_i-q_i\ge-U_i a_i,\quad r_i-q_i\le0,\quad
r_i-q_i+d_i\ge L_i(1-a_i),\quad r_i-q_i+d_i\le0.
\]

Logo (a_i=0\Rightarrow d_i\le0,r_i=q_i), e (a_i=1\Rightarrow d_i\ge0,r_i=q_i-d_i). Pequena folga numérica de (10^{-7}) amplia apenas os valores de Big-M; `deficit_bounds` não são adicionados como restrições sobre (d_i). Os limites de variáveis (0\le r_i\le\max q_i) são consequências da identidade acima, não novas restrições de admissibilidade. `realized_bounds` também não são impostas.

## Interpolação exata

Para cada função PWL pública, intervalo (j) entre nós consecutivos ((x_j,v_j)) e ((x_{j+1},v_{j+1})) recebe binária (b_j) e fração (t_j\in[0,1]):

\[
\sum_j b_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
v=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Essa disjunção representa o gráfico de interpolação linear entre nós adjacentes, inclusive nos extremos compartilhados. Usa exatamente os nós e valores publicados, sem extrapolação e sem substituir a PWL por quadrática. Os domínios dos argumentos estão contidos nos intervalos tabulados: (Q\in[-8.95,1.8]), (o_3\in[-1.025,3.0125]) e (Z\in[-10.085089006201,1.8]) pelas cotas válidas públicas (diferença de arredondamento no extremo inferior de (Z) inferior a (10^{-12})).

## Camada 2 e objetivo

\[
FOPT=\beta_0+\sum_{i=1}^8\beta_i x_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\qquad FWIT=\gamma_0+\gamma_Z Z.
\]

Os coeficientes são lidos de `layer2`. O MILP maximiza `FOPT` (o vetor de custos de SciPy minimiza `-FOPT`). O limite `FWIT <= epsilon_FWIT` é parametrizado pela interface, sem arredondar ε.

## Extensão experimental

Para cada poço (i\in\{6,7,8\}), a binária (y_i) satisfaz (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90), usando os limites originais do domínio para os Big-M. Em (q_i=90), ambos os valores são permitidos. Impõem-se ainda \(\sum y_i\le2\) e \(q_6+q_7+q_8\le300\). São exatamente as restrições matemáticas de `experimental_extension`; não se inclui WBHP ou outra condição física.

## Implementação

`solve.py` usa `scipy.optimize.milp` (HiGHS) com matriz linear esparsa. A solução é escrita em JSON pelo comando `python3 solve.py --epsilon VALUE --output FILE`, incluindo status, ε, vazões solicitadas e realizadas, R, FOPT, FWIT, gap certificado pelo solver e regimes binários. O modelo declara ótimo apenas quando o solver retorna status ótimo. Se não houver solução, o comando termina com erro, que é resultado experimental observável.
