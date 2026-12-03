# Formulação MILP pública P2

Fonte exclusiva: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). A implementação está em `solve.py` e maximiza FOPT para o parâmetro `epsilon_FWIT`.

## Variáveis e conjunto viável

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. Impõe-se (q_1=79{,}5), os sete intervalos fechados de `decision_variables.domains` e (sum_i q_i\le636). As variáveis auxiliares seguem as funções abaixo. A restrição da política é (FWIT\le\epsilon_{FWIT}).

A extensão experimental pública está ativa: para (i\in\{6,7,8\}), (y_i\in\{0,1\}), (q_i\le90+(u_i-90)y_i), (q_i\ge l_i+(90-l_i)y_i), (sum y_i\le2) e (q_6+q_7+q_8\le300). Assim, (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90); ambos são possíveis em (q_i=90). Os domínios originais permanecem vigentes.

## Funções públicas

Definem-se (Q=(\sum_i q_i-600)/20), (o_i=(q_i-80)/20), (R=\sum_i r_i), (Z=(R-600)/20) e (a_i=(r_i-80)/20). Para cada poço, o déficit (d_i) é exatamente o modelo em `layer1_deficit_models`. Coeficientes omitidos valem zero. Para INJECT3, os termos `own2` e `Q2` multiplicam, respectivamente, as **interpolantes lineares públicas** de (o_3) e (Q). Logo,

\[
d_i=\alpha_i+\beta_{o,i}o_i+\beta_{Q,i}Q+\mathbf1_{i=3}(\beta_{o2,3}P_{o2}(o_3)+\beta_{Q2,3}P_{Q2}(Q)).
\]

A definição realizada é (r_i=q_i-\min(\max(d_i,0),q_i)). Os limites auxiliares públicos asseguram (d_i\le U_i<l_i\le q_i) para os cinco déficits não nulos; nos demais, (d_i=0). Portanto, em todo o conjunto viável, `clip(d_i,0,q_i)=max(0,d_i)`. A codificação exata usa (c_i=\max(0,d_i)), uma binária (b_i), e apenas as desigualdades de disjunção

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i b_i,\quad c_i\le d_i-L_i(1-b_i),\quad r_i=q_i-c_i.
\]

`deficit_bounds` fornece (L_i,U_i) somente para as constantes desta disjunção. Não há restrições independentes (L_i\le d_i\le U_i). `realized_bounds` não é imposto ao modelo. A definição de (r_i) implica (0\le r_i\le q_i).

Para cada função pública PWL com nós ((x_j,v_j)), há uma binária (s_j) e uma coordenada (t_j) por segmento (j):

\[
\sum_j s_j=1,\qquad 0\le t_j\le s_j,\qquad
x=\sum_j[x_js_j+(x_{j+1}-x_j)t_j],\qquad
P(x)=\sum_j[v_js_j+(v_{j+1}-v_j)t_j].
\]

Essa é a união exata dos segmentos lineares fechados; nós compartilhados podem ter duas representações equivalentes. Nenhuma função PWL é substituída por um quadrado. Os intervalos dos nós abrangem os argumentos públicos: (Q\in[-8{,}95,1{,}8]), (o_3\in[-1{,}025,3{,}0125]) e (Z\in[-10{,}085089006201,1{,}8]), até o arredondamento decimal dos limites auxiliares. Assim não se usa extrapolação.

Finalmente, com os coeficientes públicos,

\[
FOPT=\alpha_F+\sum_{i=1}^8\beta_i a_i+\beta_{Z2}P_{Z2}(Z),\qquad
FWIT=\alpha_W+\beta_Z Z.
\]

O objetivo é `max FOPT`. O gap relatado é o gap de otimalidade MILP do HiGHS via `scipy.optimize.milp`; ele não é um gap físico. WBHP de 420 bar é exclusivamente validação externa e não aparece como restrição.

## Execução

`python3 solve.py --epsilon VALUE --output FILE` lê a fonte pública local, constrói o MILP e grava JSON. Para solução ótima, produz `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e `regimes`. Falha ou inviabilidade produz status e mensagem e retorna código 2; não é substituída por uma solução artificial.
