# Formulação MILP exata do problema público P2

Fonte única dos dados: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). O horizonte de 3600 dias já está incorporado nos coeficientes publicados; nenhuma conversão adicional é aplicada.

Seja \(q_i\) a vazão solicitada, \(d_i\) o déficit, \(c_i\) o corte, \(r_i\) a vazão realizada, \(R=\sum_i r_i\), \(Q=(\sum_iq_i-600)/20\), \(Z=(R-600)/20\), \(o_i=(q_i-80)/20\) e \(a_i=(r_i-80)/20\). Maximiza-se

\[
 FOPT=501555.5938340376+\sum_{i=1}^8\beta_i a_i-167.73716538798362\,P_{Z2}(Z),
\]

com \(\beta_i\) exatamente como no JSON público. Impõe-se
\(FWIT=2159936.0100392425+71980.73309472566 Z\leq\epsilon_{FWIT}\).
As únicas restrições originais de \(q\) são \(q_1=79.5\), os sete intervalos públicos e \(\sum_iq_i\leq636\).

## Déficit e corte

Cada \(d_i\) é a expressão afim publicada em \(Q\), \(o_i\), \(P_{own2}(o_3)\) e \(P_{Q2}(Q)\), usando apenas os coeficientes presentes para o poço. Coeficientes ausentes são zero. Em particular, as funções designadas `own2_INJECT3` e `Q2` são as interpolações lineares dos nós publicados, não quadrados analíticos.

Para todos os poços, o limite superior auxiliar publicado \(U_i\) para \(d_i\) é menor que o limite inferior de \(q_i\). Portanto, em toda solução original, \(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\). Para os poços com déficit não identicamente zero, usa-se uma binária \(b_i\), os limites auxiliares válidos \(L_i,U_i\), e

\[
 c_i\geq d_i,\quad c_i\geq0,\quad
 c_i\leq U_i b_i,\quad
 c_i\leq d_i-L_i(1-b_i),\quad
 r_i=q_i-c_i.
\]

Essas desigualdades representam exatamente o gráfico de \(\max(d_i,0)\). Para os poços 2, 4 e 5, \(d_i=c_i=0\). Os campos `deficit_bounds` e `realized_bounds` são usados somente como certificados para a construção, não como novas restrições explícitas sobre \(d_i\) ou \(r_i\). Os cortes Big-M apenas codificam a igualdade original de clipping; seus limites implícitos são válidos para todo o conjunto original.

## Interpolação linear exata

Para cada tabela pública \(P\), com nós \((x_j,v_j)\), introduzem-se \(\lambda_j\geq0\) e binárias \(s_k\), uma por segmento consecutivo:

\[
 \sum_j\lambda_j=1,\quad \sum_k s_k=1,\quad
 x=\sum_jx_j\lambda_j,\quad P(x)=\sum_jv_j\lambda_j,
 \quad\lambda_j\leq s_{j-1}+s_j,
\]

omitindo-se segmentos inexistentes nas extremidades. Isso força as únicas \(\lambda\) positivas a pertencerem a um único segmento, mantendo ambos os segmentos admissíveis nos nós. Não há extrapolação. São usadas três tabelas, `own2_INJECT3`, `Q2` e `Z2`. Os intervalos dos nós cobrem os argumentos alcançáveis pelo modelo público. A tabela `Z2` também permanece uma interpolação linear.

## Extensão experimental opcional

Com `--experimental`, para cada \(i\in\{6,7,8\}\), cria-se \(y_i\in\{0,1\}\), com \(q_i\leq90+(u_i-90)y_i\) e \(q_i\geq\ell_i+(90-\ell_i)y_i\). Assim \(y_i=0\) implica \(q_i\leq90\), \(y_i=1\) implica \(q_i\geq90\), e ambos são possíveis em igualdade. Acrescentam-se \(\sum y_i\leq2\) e \(q_6+q_7+q_8\leq300\). Os domínios originais continuam valendo. WBHP é somente validação física externa e não entra no MILP.

## Execução

`python3 solve.py --epsilon VALUE --output FILE` resolve o modelo base. Acrescentar `--experimental` resolve a extensão. A implementação usa `scipy.optimize.milp` (HiGHS), grava o status e o gap informado pelo solver e recalcula as saídas pelas funções públicas antes de gravá-las. Para uma instância inviável, os campos numéricos de solução são `null`.
