# Formulação MILP exata do problema público P2

Fonte única: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). A implementação está em `solve.py`; `model.json` contém as variáveis e linhas efetivamente geradas, com o limite `epsilon_FWIT` parametrizado.

## Variáveis e domínio

Para cada poço (i\), (q_i) é a vazão solicitada dentro do domínio público, com (q_1=79.5). (r_i) é a vazão realizada, (R=\sum_i r_i), (Q=(\sum_i q_i-600)/20) e (Z=(R-600)/20). Impõe-se (\sum_i q_i\le636). As demais variáveis contínuas representam valores de funções e déficits; as binárias representam segmentos de interpolação, sinal do déficit e regimes experimentais.

## Interpolação linear exata

Para cada tabela pública (f\in\{\mathrm{own2\_INJECT3},Q2,Z2\}\), com nós ((x_k,v_k)), cria-se uma binária (b_k) e uma fração contínua (t_k) por intervalo consecutivo (k):

\[
\sum_k b_k=1,\qquad 0\le t_k\le b_k,\qquad
x=\sum_k[x_kb_k+(x_{k+1}-x_k)t_k],\qquad
f=\sum_k[v_kb_k+(v_{k+1}-v_k)t_k].
\]

Esta é precisamente a união dos segmentos fechados da tabela. Nós compartilhados podem pertencer a qualquer segmento adjacente e dão o mesmo valor. A formulação não extrapola. Os argumentos são (\mathrm{own}_3=(q_3-80)/20), (Q) e (Z), respectivamente. Os valores das tabelas são usados como publicados, sem substituição por quadrados.

## Déficits e clipping

Cada déficit (d_i) é a expressão afim pública, usando os valores interpolados `own2_INJECT3` e `Q2` quando indicados. Expressões vazias valem zero. A relação pública é (r_i=q_i-\operatorname{clip}(d_i,0,q_i)).

Para os cinco poços com déficit não vazio, os limites superiores públicos de déficit são menores que o menor (q_i) do respectivo domínio. Logo (\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)) em todo o conjunto original de decisões. Introduz-se (a_i=\max(0,d_i)), binária (h_i), e constantes válidas (L_i<0<U_i), obtidas dos limites auxiliares públicos de déficit com margem de uma unidade:

\[
a_i\ge0,\quad a_i\ge d_i,\quad a_i\le U_i h_i,\quad
a_i\le d_i-L_i(1-h_i),\quad r_i=q_i-a_i.
\]

Assim, (h_i=0\) força (a_i=0\) e (d_i\le0); (h_i=1\) força (a_i=d_i\) e (d_i\ge0). A margem nas constantes Big-M cobre o arredondamento decimal dos limites publicados. Para poços sem déficit, (r_i=q_i). `deficit_bounds` não aparece como restrição adicional; `realized_bounds` não é imposto.

## Funções objetivo e limite epsilon

Definem-se exatamente

\[
FOPT=501555.5938340376+\sum_{i=1}^8\beta_i(r_i-80)/20
-167.73716538798362\,\operatorname{PWL}_{Z2}(Z),
\]

com os oito coeficientes (\beta_i) do arquivo público, e

\[
FWIT=2159936.0100392425+71980.73309472566Z.
\]

Maximiza-se (FOPT) sujeito a (FWIT\le\epsilon_{FWIT}).

## Extensão experimental pública

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}), (T=90), e limites originais (\ell_i,u_i):

\[
q_i\le T+(u_i-T)y_i,\qquad
q_i\ge\ell_i+(T-\ell_i)y_i,\qquad
\sum_{i=6}^8q_i\le300,\qquad \sum_{i=6}^8y_i\le2.
\]

Em (q_i=90), ambos os valores de (y_i) permanecem possíveis. A saída `regimes` informa os valores escolhidos pelo solver. `WBHP` é somente validação física externa no arquivo público e não integra esta formulação.

## Execução

`python3 solve.py --epsilon VALUE --output FILE`

O programa usa `scipy.optimize.milp`/HiGHS. `solver_gap` é a lacuna relativa reportada pelo solver; os valores de saída são numéricos e sujeitos às tolerâncias do solver, embora a formulação da região viável seja exata em aritmética real.
