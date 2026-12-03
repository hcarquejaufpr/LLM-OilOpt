# Formulação MILP exata do problema público P2

Fonte única: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). A extensão experimental `experimental_extension` faz parte do problema público desta execução. Não há chamada de rede, simulação física ou consulta a dados privados.

## Variáveis e funções

Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit e (r_i) a vazão realizada. (q_1=79{,}5); os demais (q_i) respeitam exatamente os intervalos publicados. Definem-se

\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_ir_i,\quad Z=(R-600)/20,\quad e_i=(r_i-80)/20.
\]

O déficit usa os coeficientes publicados: (d_i=a_i+b_i o_i+c_i Q+g_i\operatorname{PWL}_{o_3^2}(o_3)+h_i\operatorname{PWL}_{Q^2}(Q)), considerando zero cada coeficiente ausente. Para INJECT2, INJECT4 e INJECT5, (d_i=0). A realização é **exatamente** (r_i=q_i-\min(q_i,\max(0,d_i))).

Para cada função PWL publicada, com nós ordenados ((x_j,v_j)), uma variável binária (b_j) seleciona um segmento e (t_j\in[0,1]) interpola nele:

\[
\sum_j b_j=1,\qquad 0\le t_j\le b_j,\qquad
x=\sum_j[x_j b_j+(x_{j+1}-x_j)t_j],\qquad
v=\sum_j[v_j b_j+(v_{j+1}-v_j)t_j].
\]

Essa é a união exata dos segmentos fechados; os pontos de quebra podem pertencer a qualquer segmento adjacente. Usa-se essa construção separadamente para `own2_INJECT3`, `Q2` e `Z2`, com **todos os nós e valores publicados**. Não se substitui a interpolação por quadráticas nem se extrapola.

## Recorte do déficit

Os limites públicos (L_i,U_i) de `deficit_bounds` entram somente como constantes válidas na linearização; **não** se impõem (L_i\le d_i\le U_i) como restrições. Para os poços com (L_i<0<U_i), introduzem-se (c_i\ge0) e (z_i\in\{0,1\}):

\[
c_i\ge d_i,\qquad c_i\le U_i z_i,\qquad
c_i\le d_i-L_i(1-z_i),\qquad r_i=q_i-c_i.
\]

Assim, (c_i=\max(0,d_i)). Os limites públicos garantem (U_i<\min q_i) para cada poço com déficit; portanto (\min(q_i,\max(0,d_i))=\max(0,d_i)) no domínio inteiro. No caso (L_i\ge0), usa-se (r_i=q_i-d_i); no caso (U_i\le0), usa-se (r_i=q_i). Nenhum limite de `realized_bounds` é imposto sobre (r_i). Os limites de déficit e realização são apenas auxiliares para justificar constantes válidas e a cobertura dos nós PWL.

## Restrições e objetivo

\[
\sum_i q_i\le636,\qquad
\operatorname{FWIT}=2159936.0100392425+71980.73309472566 Z\le\epsilon_{\rm FWIT}.
\]

O objetivo maximizado é a função pública completa

\[
\operatorname{FOPT}=501555.5938340376+
\sum_{i=1}^8\beta_i e_i-167.73716538798362\operatorname{PWL}_{Z^2}(Z),
\]

com os oito \(\beta_i\) lidos diretamente de `layer2.FOPT.coefficients`. O solver minimiza o negativo da parte variável; a constante não altera o ótimo. `FWIT <= epsilon_FWIT` é inserida em forma algébrica equivalente, sem arredondar o parâmetro.

Para (i\in\{6,7,8\}), a extensão experimental introduz (y_i\in\{0,1\}), com

\[
q_i\le90+(\bar q_i-90)y_i,\qquad q_i\ge90y_i,\qquad
\sum_{i=6}^8q_i\le300,\qquad\sum_{i=6}^8y_i\le2.
\]

Os intervalos originais de (q_i) continuam válidos. Em (q_i=90), ambos os regimes são permitidos. A segunda desigualdade usa (q_i>0) dos domínios públicos. Não há restrição WBHP; o limite de 420 bar é apenas para validação física externa.

## Implementação e saída

`python3 solve.py --epsilon VALUE --output FILE` monta o MILP com `scipy.optimize.milp`/HiGHS. A saída contém o status, as vazões solicitadas e realizadas por poço, (R), FOPT, FWIT, gap informado pelo solver e os três regimes. Para solução ótima, as funções públicas são recalculadas diretamente, sem usar os valores intermediários da linearização, e comparadas com as vazões do MILP. Para problema inviável, os campos de solução são nulos. Erros geram `status: error`, mensagem e código de saída 1.
