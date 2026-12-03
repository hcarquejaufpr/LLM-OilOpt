# Formulação MILP do problema público P2

Fonte única de coeficientes, domínios e nós: `shared/problema_p2_public.json` (SHA-256 `e5dd7c1a89d87f5220a8bfbeba42f174bb10cee5f4d223f21b99c6682bfb222b`). O modelo maximiza **FOPT do surrogate público** para o parâmetro `epsilon_FWIT`. A solução ótima e o gap dizem respeito a este MILP.

## Variáveis e conjunto viável

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada pelo modelo. (q_1=79{,}5); os demais (q_i) seguem exatamente os intervalos `decision_variables.domains`. Impõem-se (sum_iq_i\le636) e (FWIT\le\epsilon_{FWIT}). Não há restrição WBHP no MILP.

Os recursos experimentais públicos também integram o conjunto viável. Para (i\in\{6,7,8\}), (y_i\in\{0,1\}), (T=90), e (l_i,u_i) são os limites de (q_i):

\[
q_i\le T+(u_i-T)y_i,\qquad q_i\ge l_i+(T-l_i)y_i.
\]

Assim, (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90); ambas as escolhas são possíveis em (q_i=90). Também se impõem (\sum_{i=6}^8 y_i\le2) e (q_6+q_7+q_8\le300). Os domínios originais continuam ativos.

## Interpolação linear exata

Cada função pública com nós ((x_j,v_j)), (j=0,\ldots,n), usa um binário (b_j) e uma variável contínua (t_j) para cada segmento (j=0,\ldots,n-1):

\[
\sum_j b_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
v=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

O único segmento ativo fornece interpolação linear entre seus dois nós, inclusive nas extremidades. Nenhuma função PWL é substituída por quadrática; os valores tabulados são usados literalmente. São construídos os três grafos `own2_INJECT3`, `Q2` e `Z2`. Os intervalos dos nós cobrem os argumentos permitidos pelo conjunto público, portanto o grafo não acrescenta corte de viabilidade. Não há extrapolação.

## Camadas do surrogate e clipping

Defina (Q=(\sum_iq_i-600)/20), (o_i=(q_i-80)/20), (R=\sum_ir_i), (Z=(R-600)/20), e (a_i=(r_i-80)/20). Cada déficit (d_i) segue os coeficientes de `layer1_deficit_models`: intercepto, termos lineares (o_i,Q) e, para (i=3), os valores interpolados `own2_INJECT3` e `Q2`.

A definição pública é (r_i=q_i-\operatorname{clip}(d_i,0,q_i)). Os limites auxiliares públicos certificam (d_i\le U_i<\min q_i) em todos os oito poços. Logo o ramo superior do clipping nunca é atingido, e sua **mesma função** equivale a (r_i=q_i-\max(0,d_i)). Os `deficit_bounds` são usados somente para validar essa implicação e definir Big-M; não são adicionados como restrições em (d_i). Os `realized_bounds` também não são impostos. Os limites triviais (0\le r_i\le\max q_i) são consequências do clipping.

Quando (L_i<0<U_i), introduza (c_i=\max(0,d_i)) e binário (h_i), com

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le U_i h_i,\quad c_i\le d_i-L_i(1-h_i),\quad r_i=q_i-c_i.
\]

Se o intervalo certificado tem sinal fixo, usa-se diretamente (c_i=d_i) ou (c_i=0). Isso preserva também o ponto (d_i=0).

Por fim, com os coeficientes públicos,

\[
FOPT=\beta_0+\sum_{i=1}^8\beta_i a_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\qquad FWIT=\gamma_0+\gamma_ZZ.
\]

O objetivo é maximizar FOPT. `solve.py` lê o JSON público a cada execução e resolve o MILP com SciPy/HiGHS. `solver_gap` é o gap relativo informado pelo solver. Um status `optimal` significa ótimo do MILP dentro da tolerância numérica do solver, não ótimo físico global. Para epsilon inviável, o programa grava status `infeasible` com valores de solução nulos e sai com erro.

## Uso

```bash
python3 solve.py --epsilon 1943993.810755 --output resultado.json
```
