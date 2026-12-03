# Formulação MILP exata do problema P2 público

Fonte única: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). Os coeficientes, domínios, nós e valores usados pelo código são lidos diretamente desse JSON, sem substituição por funções quadráticas.

## Variáveis e objetivo

Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit da camada 1, (c_i) o déficit recortado e (r_i=q_i-c_i) a vazão realizada. Definem-se

\[
Q=(\sum_i q_i-600)/20,\qquad R=\sum_i r_i,\qquad Z=(R-600)/20.
\]

O modelo maximiza exatamente a função pública

\[
FOPT=501555.5938340376+\sum_{i=1}^{8}\beta_i(r_i-80)/20
      -167.73716538798362\,P_{Z2}(Z),
\]

com os oito \(\beta_i\) do JSON. A segunda resposta é
\(FWIT=2159936.0100392425+71980.73309472566 Z\), e a restrição paramétrica é \(FWIT\le\epsilon_{FWIT}\).

Os déficits são as expressões da seção `layer1_deficit_models`: `own_i=(q_i-80)/20`, termo `own2` de INJECT3 igual a \(P_{own2}(own_3)\), e termo `Q2` igual a \(P_{Q2}(Q)\). Coeficientes ausentes são zero. Em particular, `own_i` de INJECT6, INJECT7 e INJECT8 usa o respectivo \(q_i\).

## Gráficos PWL

Cada uma das três funções \(P\) é a interpolação linear **entre nós públicos consecutivos, sem extrapolação**. Para cada segmento \(s\), com extremos \((x_s,v_s)\) e \((x_{s+1},v_{s+1})\), introduzem-se \(b_s\in\{0,1\}\) e \(t_s\ge0\):

\[
\sum_s b_s=1,\quad 0\le t_s\le b_s,\quad
x=\sum_s[x_s b_s+(x_{s+1}-x_s)t_s],\quad
P(x)=\sum_s[v_s b_s+(v_{s+1}-v_s)t_s].
\]

Portanto um único segmento está ativo e o par \((x,P(x))\) pertence exatamente ao seu gráfico. Valores de nós compartilhados podem ter duas representações auxiliares, com o mesmo valor da função. Isto não altera o conjunto viável das variáveis originais.

## Recorte exato

O JSON fornece limites auxiliares válidos \(L_i\le d_i\le U_i\), usados apenas para Big-M. Para os poços com déficit variável, uma binária \(h_i\) e as desigualdades abaixo impõem \(c_i=\max(0,d_i)\):

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le d_i-L_i(1-h_i),\quad c_i\le U_i h_i.
\]

Os três déficits identicamente nulos têm \(c_i=0\). Como o maior limite público \(U_i\) é 5,889184739362 e toda vazão solicitada é pelo menos 34,5, vale \(d_i<q_i\) em todo o domínio admissível. Assim \(c_i=\max(0,d_i)=\operatorname{clip}(d_i,0,q_i)\) e \(r_i=q_i-c_i\) reproduz exatamente a definição pública. `deficit_bounds` e `realized_bounds` não são aplicados como restrições adicionais sobre \(d_i\) ou \(r_i\).

## Restrições de decisão

Mantêm-se \(q_1=79,5\), os sete domínios publicados e \(\sum_i q_i\le636\). A extensão experimental publicada também é aplicada. Para \(i\in\{6,7,8\}\), com domínio \([l_i,u_i]\), a binária de regime \(y_i\) satisfaz

\[
q_i\le90+(u_i-90)y_i,\qquad
q_i\ge l_i+(90-l_i)y_i,\qquad
\sum_{i=6}^{8}y_i\le2,\qquad q_6+q_7+q_8\le300.
\]

Em \(q_i=90\), ambos os regimes permanecem possíveis. O limite WBHP de 420 bar é somente de validação física externa e não entra no MILP.

## Solução e interface

`python3 solve.py --epsilon VALUE --output FILE` lê o JSON público, constrói o MILP e usa `scipy.optimize.milp` (HiGHS). A saída contém status, epsilon, vazões solicitadas e realizadas, R, FOPT, FWIT, gap reportado pelo solver e o mapa de regimes. Se o problema for inviável, os campos numéricos sem solução são `null`. A exatidão aqui é da representação matemática PWL e do conjunto viável; a solução computacional está sujeita às tolerâncias numéricas do solver.
