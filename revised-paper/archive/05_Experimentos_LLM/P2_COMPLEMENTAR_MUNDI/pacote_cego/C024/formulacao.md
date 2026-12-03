# Formulação MILP exata do problema público P2

Fonte única de dados: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). O parâmetro de entrada é \(\epsilon_{FWIT}\). O modelo maximiza FOPT. Todas as funções PWL abaixo são interpolações lineares entre os nós públicos, sem extrapolação.

## Variáveis e restrições originais

Para cada poço \(i\), \(q_i\) é a vazão solicitada, \(d_i\) o déficit e \(r_i\) a vazão realizada. \(q_1=79.5\), os demais \(q_i\) pertencem aos intervalos públicos, e \(\sum_iq_i\le636\). Definem-se

\[
 Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
 Z=(\sum_ir_i-600)/20,\quad a_i=(r_i-80)/20.
\]

Cada \(d_i\) é exatamente a combinação de coeficientes de `layer1_deficit_models`: intercepto, \(o_i\), \(Q\), e, quando presentes, os valores PWL públicos `own2_INJECT3` e `Q2`. Entradas vazias dão \(d_i=0\). A definição de realização é \(r_i=q_i-\operatorname{clip}(d_i,0,q_i)\).

Para cada poço com déficit não nulo, o limite superior público válido \(U_i\) satisfaz \(U_i<\min q_i\). Portanto, em todo o domínio original, \(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\). Introduzindo \(x_i=\max(d_i,0)\) e \(b_i\in\{0,1\}\), com \(L_i,U_i\) dos limites auxiliares públicos, a formulação exata é

\[
 x_i\ge d_i,\quad x_i\ge0,\quad
 x_i\le d_i-L_i(1-b_i),\quad x_i\le U_i b_i,\quad r_i=q_i-x_i.
\]

Os valores \(L_i,U_i\) aparecem somente nos coeficientes Big M. **Não** são adicionadas restrições \(L_i\le d_i\le U_i\), nem restrições sobre `realized_bounds`. A prova pública de validade desses limites garante a equivalência do Big M ao recorte. Poços com déficit identicamente zero usam \(r_i=q_i\).

## Grafo exato das interpolações

Para cada função PWL com nós \((t_j,v_j)\), argumento \(s\), valor \(p\), pesos \(\lambda_j\ge0\) e indicadores de segmento \(z_k\in\{0,1\}\):

\[
 \sum_j\lambda_j=1,\quad \sum_{k=0}^{n-2}z_k=1,\quad
 s=\sum_jt_j\lambda_j,\quad p=\sum_jv_j\lambda_j,\quad
 \lambda_j\le z_{j-1}+z_j.
\]

Indicadores inexistentes nas extremidades valem zero. Assim, somente os dois nós adjacentes de um segmento podem receber peso. Essa construção é aplicada a `own2_INJECT3`, `Q2` e `Z2`; os valores públicos arredondados são usados literalmente. A cobertura dos nós alcança os argumentos possíveis do problema, então os grafos não alteram o conjunto viável. Nenhuma função PWL é substituída por uma função quadrática.

## Objetivo e limite FWIT

\[
 \max\ FOPT=\beta_0+\sum_{i=1}^8\beta_i a_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
 \qquad FWIT=\gamma_0+\gamma_ZZ\le\epsilon_{FWIT}.
\]

Os coeficientes \(\beta,\gamma\) são exatamente os de `layer2`. O horizonte de 3600 dias já está incorporado aos valores públicos e não cria uma restrição adicional. WBHP tem papel de validação externa e não entra no MILP.

## Extensão experimental pública

Para \(i\in\{6,7,8\}\), o binário \(y_i\) satisfaz \(q_i\le90+(\overline q_i-90)y_i\) e \(q_i\ge\underline q_i+(90-\underline q_i)y_i\). As duas escolhas são possíveis em \(q_i=90\). Também se impõem \(\sum_{i=6}^8y_i\le2\) e \(q_6+q_7+q_8\le300\). Os domínios originais continuam válidos. `regimes` no resultado informa esses binários. Essas são restrições matemáticas experimentais, sem nova validação física.

## Implementação

`solve.py` monta o MILP a partir do JSON público e usa `scipy.optimize.milp` (HiGHS), com tolerância relativa de gap solicitada de \(10^{-9}\) e limite de 300 segundos. O programa recalcula \(r_i\), FOPT e FWIT diretamente das funções públicas antes de gravar uma solução. Exemplo: `python3 solve.py --epsilon 2159936.010039 --output resultado.json`. Status `limit` pode conter um incumbente com gap positivo; `infeasible` e `error` têm campos de solução nulos.
