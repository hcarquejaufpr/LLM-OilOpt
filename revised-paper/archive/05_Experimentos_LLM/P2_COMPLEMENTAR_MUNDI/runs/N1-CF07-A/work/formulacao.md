# Formulação MILP exata do problema público P2

## Dados e conjunto viável

Todas as constantes, inclusive os nós e valores das três funções interpoladas, são lidas de `shared/problema_p2_public.json`. Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit, (c_i) o déficit truncado e (r_i) a vazão realizada. Impõem-se apenas (q_1=79.5), os domínios públicos de (q_2,…,q_8), (sum_i q_ile636), as igualdades abaixo e (FWITleepsilon_{FWIT}). Não há restrição de WBHP.

Defina

\[
 Q=(\sum_iq_i-600)/20,\qquad o_i=(q_i-80)/20,
 \qquad Z=(\sum_ir_i-600)/20,\qquad a_i=(r_i-80)/20.
\]

Os déficits são exatamente os modelos públicos. Coeficientes ausentes valem zero:

\[
 d_i=\alpha_i+\beta_{o,i}o_i+\beta_{Q,i}Q
       +\beta_{o2,i}\operatorname{PWL}_{o2}(o_3)
       +\beta_{Q2,i}\operatorname{PWL}_{Q2}(Q).
\]

As saídas são

\[
 r_i=q_i-\operatorname{clip}(d_i,0,q_i),
\]

\[
 FOPT=501555.5938340376+\sum_{i=1}^8\beta_i a_i
      -167.73716538798362\operatorname{PWL}_{Z2}(Z),
\]

com os oito \(\beta_i\) de `layer2.FOPT.coefficients`, e

\[
 FWIT=2159936.0100392425+71980.73309472566 Z.
\]

O objetivo é maximizar \(FOPT\). Na implementação, a restrição de FWIT aparece na forma algebricamente equivalente \(Z\le(\epsilon_{FWIT}-2159936.0100392425)/71980.73309472566\).

## Grafo exato da interpolação

Para cada uma das funções `own2_INJECT3`, `Q2` e `Z2`, sejam \((x_j,y_j)\), \(j=0,\ldots,m\), seus pares públicos. Para cada segmento \(j<m\), introduza \(b_j\in\{0,1\}\) e \(0\le t_j\le b_j\). Impõe-se

\[
 \sum_{j=0}^{m-1}b_j=1,\qquad
 x=\sum_{j=0}^{m-1}\bigl[x_jb_j+(x_{j+1}-x_j)t_j\bigr],
\]
\[
 y=\sum_{j=0}^{m-1}\bigl[y_jb_j+(y_{j+1}-y_j)t_j\bigr].
\]

Um único segmento é ativo; nesse segmento \(t_j\) percorre todo o intervalo fechado. Isso reproduz a interpolação linear entre nós, incluindo os extremos, e impede extrapolação. Os valores públicos dos nós são usados literalmente; nenhuma função quadrática substitui a interpolação.

## Truncamento exato

Para cada déficit não identicamente nulo, os limites auxiliares públicos \(L_i\le d_i\le U_i\) são válidos para todo o conjunto viável original. Em todos esses poços, \(U_i<\min q_i\): os maiores \(U_i\) são, respectivamente, 2.243321, 3.841546, 5.582933, 5.144798 e 5.889185 para INJECT1, 3, 6, 7 e 8. Logo, em todo ponto originalmente viável, \(\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)\). Essa conclusão elimina somente um ramo impossível do truncamento; não altera o conjunto viável.

Com \(b_i\in\{0,1\}\), a implementação usa

\[
 c_i\ge0,\quad c_i\ge d_i,\quad
 c_i\le U_i b_i,\quad
 c_i\le d_i-L_i(1-b_i),\quad r_i=q_i-c_i.
\]

Se \(b_i=0\), resulta \(c_i=0\) e \(d_i\le0\); se \(b_i=1\), resulta \(c_i=d_i\) e \(d_i\ge0\). Nos poços INJECT2, 4 e 5, o modelo público define \(d_i=0\), portanto \(c_i=0\) e \(r_i=q_i\). Os `deficit_bounds` são usados exclusivamente como constantes Big-M, sem linhas adicionais que restrinjam \(d_i\). Os `realized_bounds` também não são impostos como restrições; servem apenas para validar a cobertura dos nós públicos de \(Z2\).

## Execução e verificação

`python3 solve.py --epsilon VALUE --output FILE` resolve o MILP com `scipy.optimize.milp`/HiGHS. O JSON de saída sempre contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e `regimes`. `regimes` contém os binários de truncamento para os cinco poços que têm déficit não nulo: 1 indica \(d_i\ge0\), e 0 indica \(d_i\le0\). Quando não há solução, os campos numéricos de solução e `regimes` são nulos. A implementação recalcula as vazões realizadas, FOPT e FWIT diretamente das funções públicas antes de publicar uma solução, verificando a concordância com o MILP e o limite solicitado.

`model.json` registra os dados e a estrutura da formulação; `evidence.json` registra os resultados dos cinco valores públicos de epsilon e um ensaio inviável. A formulação é exata como MILP sobre os coeficientes decimais fornecidos; os valores numéricos produzidos pelo solver ficam sujeitos às tolerâncias usuais de ponto flutuante.
