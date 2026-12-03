# Formulação MILP exata do problema público P2

A instância é `shared/problema_p2_public.json` (esquema v3). O modelo inclui a extensão experimental. O parâmetro de entrada é \(\epsilon_{FWIT}\); maximiza-se \(FOPT\).

## Variáveis e conjunto viável

Para cada poço \(i\), \(q_i\) é a vazão solicitada e \(r_i\) a realizada. Fixa-se \(q_1=79{,}5\); os outros \(q_i\) pertencem exatamente aos domínios públicos. Impõe-se \(\sum_i q_i\le636\). Definem-se \(Q=(\sum_iq_i-600)/20\), \(o_i=(q_i-80)/20\), \(Z=(\sum_i r_i-600)/20\) e \(a_i=(r_i-80)/20\).

Os déficits \(d_i\) são as expressões da tabela `layer1_deficit_models`: intercepto, termos `own` e `Q` e, em INJECT3, os termos `own2` e `Q2` avaliados **por interpolação linear** nas tabelas públicas. Um modelo de déficit vazio significa \(d_i=0\). Em todos os poços, \(r_i=q_i-\operatorname{clip}(d_i,0,q_i)\).

Para cada tabela PWL com nós \((x_j,v_j)\), são usadas variáveis \(\lambda_j\ge0\) e binárias \(s_j\), uma por segmento. As equações são

\[
\sum_j\lambda_j=1,\quad \sum_js_j=1,\quad
\lambda_j\le s_{j-1}+s_j,\quad
x=\sum_jx_j\lambda_j,\quad v=\sum_jv_j\lambda_j,
\]

com segmentos inexistentes tratados como zero. Isto escolhe exatamente um par de nós adjacentes, inclusive nos pontos de quebra. A mesma construção é aplicada a `own2_INJECT3`, `Q2` e `Z2`, com todos os nós e valores públicos. Não há extrapolação nem substituição por funções quadráticas.

Para os poços de déficit não vazio, os limites públicos válidos \(L_i\le d_i\le U_i\) satisfazem \(U_i<\min q_i\). Logo, no domínio original, \(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\). Seja \(c_i\) esse valor e \(b_i\) binária. A linearização é

\[
 c_i\ge0,\quad c_i\ge d_i,\quad
 c_i\le d_i-L_i(1-b_i),\quad c_i\le U_i b_i,\quad
 r_i=q_i-c_i.
\]

Os limites de `deficit_bounds` são utilizados somente para os coeficientes Big-M, e `realized_bounds` não é imposto. Não há restrição adicional sobre \(d_i\) ou \(r_i\).

## Objetivo e orçamento de água

Com os coeficientes públicos de `layer2`,

\[
 FOPT=\alpha+\sum_{i=1}^8\beta_i a_i+\beta_{Z2}\,\operatorname{PWL}_{Z2}(Z),
 \qquad FWIT=\gamma+\delta Z.
\]

Maximiza-se \(FOPT\) sujeito a \(FWIT\le\epsilon_{FWIT}\). A implementação minimiza o negativo da parte variável do objetivo; o intercepto é restaurado na saída. `WBHP` permanece apenas validação externa, sem restrição no MILP.

## Extensão experimental

Para \(i\in\{6,7,8\}\), \(y_i\in\{0,1\}\), \(l_i\) e \(u_i\) são os extremos do domínio público, e \(T=90\). Impõem-se

\[
q_i\le T+(u_i-T)y_i,\qquad
q_i\ge l_i+(T-l_i)y_i,\qquad
\sum_{i=6}^8y_i\le2,\qquad
\sum_{i=6}^8q_i\le300.
\]

Em \(q_i=90\), ambos os regimes são permitidos. A saída `regimes` contém os três valores binários.

## Interface e verificação

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e `regimes`. Em inviabilidade, os campos de solução são `null`. Valores reportados são recalculados independentemente a partir de \(q\), das interpolantes públicas e da função `clip`; divergência numérica material é sinalizada como erro. `model.json` contém a matriz MILP esparsa com a linha de orçamento parametrizada. `evidence.json` documenta as execuções dos cinco candidatos públicos e de um caso inviável.
