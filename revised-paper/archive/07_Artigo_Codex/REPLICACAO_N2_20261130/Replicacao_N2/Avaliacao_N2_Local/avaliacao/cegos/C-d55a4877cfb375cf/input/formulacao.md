# Formulação MILP exata do problema público P2

Fonte exclusiva: `shared/problema_p2_public.json`. O parâmetro de execução é `epsilon_FWIT`; as restrições de regime da `experimental_extension` estão ativas porque constam da especificação pública desta instância.

## Variáveis e relações originais

Para cada poço (i=1,\ldots,8), (q_i) é a vazão solicitada e (r_i) a realizada. Fixar (q_1=79{,}5), respeitar os sete intervalos de `decision_variables.domains` e impor (\sum_i q_i\le636). Definir

\[
 Q=(\sum_i q_i-600)/20,\quad o_i=(q_i-80)/20,\quad
 d_i=\alpha_i+\beta_i o_i+\gamma_i Q+\delta_i P_{o^2}(o_i)+\eta_iP_{Q^2}(Q),
\]

com apenas os coeficientes presentes em `layer1_deficit_models` para cada poço (ausentes valem zero). As funções (P_{o^2}) e (P_{Q^2}) são **as interpolações lineares dos nós e valores públicos**; seus nomes não autorizam substituir as funções por quadráticas. Impor

\[
 r_i=q_i-\operatorname{clip}(d_i,0,q_i),\quad
 Z=(\sum_i r_i-600)/20,
\]

\[
 FOPT=\alpha_F+\sum_{i=1}^8\beta_i^F(r_i-80)/20+\beta_{Z2}^F P_{Z^2}(Z),
 \qquad FWIT=\alpha_W+\beta_Z^W Z.
\]

Todos os coeficientes são lidos do JSON público. Maximizar `FOPT` sujeito a (FWIT\le\epsilon_{FWIT}). O horizonte de 3.600 dias já está incorporado nos coeficientes públicos e não cria outra equação. O limite WBHP de 420 bar é apenas validação externa.

## Grafo exato de cada interpolação

Para cada função pública com nós consecutivos ((x_j,v_j)), (j=0,\ldots,n), usar binários (b_j) e frações contínuas (t_j), (j=0,\ldots,n-1):

\[
 \sum_j b_j=1,\quad 0\le t_j\le b_j,\quad
 x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
 P(x)=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Logo, o ponto pertence exatamente a um segmento do grafo, sem extrapolação. Em nó comum, qualquer segmento adjacente pode representá-lo com o mesmo valor. Isso é aplicado a `own2_INJECT3`, `Q2` e `Z2`.

## Clip exato

Os limites públicos `deficit_bounds` são válidos sobre o conjunto de vazões original e são usados somente para Big-M. Para cada poço, o maior déficit público é estritamente inferior ao menor (q_i); portanto, em todo ponto admissível, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). Com (c_i=\max(d_i,0)), binário (h_i) e constantes válidas (L_i\le d_i\le U_i), implementar

\[
 c_i\ge0,\quad c_i\ge d_i,\quad c_i\le d_i-L_i(1-h_i),\quad c_i\le U_i h_i,\quad r_i=q_i-c_i.
\]

O código usa os limites públicos com folga numérica de (10^{-7}). Nenhuma linha (L_i\le d_i\le U_i) ou limite `realized_bounds` é adicionada como restrição autônoma. Os Big-M implicam os limites válidos; por serem garantidos em todo o conjunto original, não eliminam soluções desse conjunto. Para poços com déficit identicamente zero, a mesma construção força (c_i=0).

## Extensão experimental

Para (i\in\{6,7,8\}), incluir binário (y_i) e limite (T=90):

\[
 q_i\le T+(\overline q_i-T)y_i,\qquad
 q_i\ge \underline q_i+(T-\underline q_i)y_i,
\]

\[
 y_6+y_7+y_8\le2,\qquad q_6+q_7+q_8\le300.
\]

Assim, (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90). Ambos são permitidos em (q_i=90), como especificado. Os domínios originais permanecem.

## Implementação e saída

`python3 solve.py --epsilon VALUE --output FILE` resolve pelo HiGHS via `scipy.optimize.milp`. FOPT e FWIT são escalados internamente por (10^5) e (10^6), respectivamente, sem mudar o modelo; a saída retorna as unidades originais. `solver_gap` é o gap relativo relatado pelo solver, não uma medida de fidelidade física. O status `optimal` significa ótimo global do MILP formulado dentro das tolerâncias numéricas do solver. Para instância inviável, os campos de solução são `null`.
