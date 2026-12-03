# Formulação MILP exata do problema público P2

## Dados, domínio e objetivo

Seja \(I=\{1,\ldots,8\}\), com os nomes na ordem de `wells` do JSON público. \(q_i\) é a injeção solicitada e \(r_i\) a realizada. Fixamos \(q_1=79.5\); para \(i=2,\ldots,8\), usamos exatamente os intervalos de `decision_variables.domains`. A única restrição coletiva de solicitação é \(\sum_i q_i\le636\). Definimos

\[
Q=(\sum_iq_i-600)/20,\quad u_i=(q_i-80)/20,\quad
R=\sum_i r_i,\quad Z=(R-600)/20,\quad v_i=(r_i-80)/20.
\]

O modelo maximiza

\[
FOPT=501555.5938340376+\sum_{i=1}^8\beta_i v_i
-167.73716538798362\,P_{Z2}(Z),
\]

com os oito \(\beta_i\) de `layer2.FOPT.coefficients`. Impomos apenas a restrição de política

\[
FWIT=2159936.0100392425+71980.73309472566 Z\le\epsilon_{FWIT}.
\]

O código minimiza o negativo da parte variável de FOPT e divide a desigualdade FWIT pelo coeficiente positivo de \(Z\). O termo constante omitido do objetivo não altera o ótimo. O horizonte de 3600 dias é metadado: as equações públicas já definem FOPT e FWIT e não pedem multiplicação por esse número.

## Interpolação linear exata

Para cada tabela pública \(P\), com nós \((x_j,y_j)\), \(j=0,\ldots,n\), introduzimos binários \(b_j\) e contínuas \(t_j\), \(j=0,\ldots,n-1\):

\[
\sum_j b_j=1,\qquad 0\le t_j\le b_j,\qquad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\qquad
P(x)=\sum_j[y_jb_j+(y_{j+1}-y_j)t_j].
\]

Assim, exatamente um segmento consecutivo é escolhido; nele \(t_j\) é a fração de interpolação. Não há extrapolação, aproximação quadrática ou restrição de convexidade sobre os valores. Aplicamos a construção a `own2_INJECT3` em \(u_3\), `Q2` em \(Q\) e `Z2` em \(Z\). Todos os números dos nós e valores são lidos literalmente do JSON público.

Os domínios implicam \(Q\in[-8.95,1.8]\) e \(u_3\in[-1.025,3.0125]\), que coincidem com os nós extremos. Os limites auxiliares públicos de \(r_i\), junto com \(R\le\sum q_i\le636\), dão \(Z\in[-10.0850890062015,1.8]\); a diferença de \(5\cdot10^{-13}\) entre o extremo inferior calculado e o nó publicado decorre do arredondamento decimal dos limites auxiliares. Essa tolerância numérica não constitui uma restrição adicional do modelo.

## Déficit e realização

Para cada poço, \(d_i\) segue `layer1_deficit_models` exatamente: intercepto, termos lineares em \(u_i\) e \(Q\), e, somente para INJECT3, os termos \(0.17884392421295806 P_{own2}(u_3)\) e \(0.019654062343378798 P_{Q2}(Q)\). Coeficientes ausentes valem zero. A função pública é

\[
r_i=q_i-\operatorname{clip}(d_i,0,q_i).
\]

Para INJECT2, INJECT4 e INJECT5, \(d_i=0\) e implementamos \(r_i=q_i\). Em cada outro poço, o limite superior auxiliar publicado de \(d_i\) é estritamente menor que o limite inferior de \(q_i\). Portanto, em todo ponto admissível, \(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\), sem descartar qualquer ramo alcançável. Com \(c_i=\max(d_i,0)\), binário \(h_i\), \(M_i^- =\max(0,-L_i)+10^{-7}\) e \(M_i^+=\max(0,U_i)+10^{-7}\), onde \([L_i,U_i]\) é `deficit_bounds`, usamos

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le d_i+M_i^-(1-h_i),\quad c_i\le M_i^+h_i,\quad
r_i=q_i-c_i.
\]

Se \(h_i=0\), resulta \(c_i=0\) e \(d_i\le0\); se \(h_i=1\), resulta \(c_i=d_i\) e \(d_i\ge0\). Os limites `deficit_bounds` aparecem apenas como coeficientes Big-M; não são impostos sobre \(d_i\). `realized_bounds` também não são impostos sobre \(r_i\). A folga \(10^{-7}\) protege o arredondamento dos limites publicados e não muda a função representada.

## Semântica e implementação

`solve.py` lê `shared/problema_p2_public.json`, constrói as três tabelas e as equações com SciPy/HiGHS, e resolve para o `--epsilon` solicitado. Reavalia independentemente o déficit, o clipping, FOPT e FWIT no ponto retornado antes de gravar o JSON. `solver_gap` é o gap relativo informado pelo solucionador para o objetivo linear usado. Se o MILP for inviável, o arquivo contém `status: infeasible` e valores `null` para campos sem solução.

Nenhuma restrição WBHP foi incluída: o limite publicado é somente para validação física externa. O JSON público atual não contém `experimental_extension`; por isso não há regimes. Se um arquivo futuro o contiver, o programa falha explicitamente em vez de ignorar suas restrições.
