# Formulação MILP exata do problema P2 público

## Dados e objetivo

Os coeficientes e nós são lidos de `shared/problema_p2_public.json`. Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. (q_1=79{,}5), as demais (q_i) pertencem aos intervalos públicos, e (sum_i q_i\le636). A função objetivo é maximizar `FOPT`, sujeita a `FWIT <= epsilon_FWIT`. O modelo inclui a extensão experimental, pois ela está presente no JSON público.

Definimos (Q=(\sum_iq_i-600)/20), (o_i=(q_i-80)/20), (R=\sum_i r_i), (Z=(R-600)/20) e (a_i=(r_i-80)/20). Os déficits são exatamente as combinações lineares dos coeficientes `layer1_deficit_models`, substituindo os termos `own2` e `Q2` de INJECT3 pelos interpolantes públicos (P_{o^2}(o_3)) e (P_{Q^2}(Q)). Esses símbolos designam **interpolação linear nos nós publicados**, não quadrados analíticos. Para os modelos vazios, (d_i=0).

## Grafo de cada interpolante

Para nós ((x_j,v_j)), (j=0,\ldots,n), criamos (s_j\in\{0,1\}) e (t_j\in[0,1]) para cada intervalo (j<n). Impomos

\[
\sum_{j=0}^{n-1}s_j=1,\quad 0\le t_j\le s_j,\quad
x=\sum_{j=0}^{n-1}[x_js_j+(x_{j+1}-x_j)t_j],\quad
P(x)=\sum_{j=0}^{n-1}[v_js_j+(v_{j+1}-v_j)t_j].
\]

Assim, exatamente um segmento é selecionado. Nos nós comuns, qualquer dos dois segmentos adjacentes dá o mesmo valor. Não há extrapolação. Essa construção é usada para `own2_INJECT3`, `Q2` e `Z2`.

## Déficit e realização

O clipping público é (c_i=\min(\max(d_i,0),q_i)) e (r_i=q_i-c_i). Os limites superiores públicos de (d_i) são, para todo poço, menores que o limite inferior de (q_i). Portanto (\max(d_i,0)<q_i) em todo o domínio admissível, e a mesma função é (c_i=\max(d_i,0)). Isso elimina apenas um ramo matematicamente impossível do clipping, sem mudar o conjunto viável.

Para cada déficit não identicamente nulo, criamos (b_i\in\{0,1\}), (M_i^-=\max(0,-L_i)+10^{-7}) e (M_i^+=\max(0,U_i)+10^{-7}), usando os intervalos públicos ([L_i,U_i]) exclusivamente para calcular constantes válidas. Impomos

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le d_i+M_i^-(1-b_i),\quad c_i\le M_i^+b_i,\quad
r_i=q_i-c_i.
\]

Não há limites adicionais impostos diretamente sobre (d_i) ou (r_i). Os limites auxiliares `deficit_bounds` e `realized_bounds` não são restrições do modelo.

## Produção, água e extensão experimental

Os coeficientes públicos dão

\[
\mathrm{FOPT}=\beta_0+\sum_{i=1}^8\beta_i a_i+\beta_{Z2}P_{Z^2}(Z),\qquad
\mathrm{FWIT}=\gamma_0+\gamma_Z Z\le\epsilon_{FWIT}.
\]

Para (i\in\{6,7,8\}), a variável experimental (y_i\in\{0,1\}) satisfaz

\[
q_i\le90+(u_i-90)y_i,\qquad
q_i\ge\ell_i+(90-\ell_i)y_i,\qquad
\sum_{i=6}^8y_i\le2,\qquad
q_6+q_7+q_8\le300.
\]

Com (y_i=0), (q_i\le90); com (y_i=1), (q_i\ge90). A igualdade (q_i=90) admite ambos. Os intervalos originais continuam valendo. `WBHP_limit_bar` tem somente função de validação externa e não integra o MILP.

## Implementação e saída

`solve.py` constrói a matriz esparsa e chama `scipy.optimize.milp` (HiGHS) com `mip_rel_gap=1e-9`. `model.json` contém as 149 variáveis, 104 linhas e 63 variáveis binárias da instância simbólica. Sua linha `epsilon_parameter.row` tem limite superior substituído pelo valor da CLI a cada execução; o zero serializado é apenas um marcador. O arquivo também registra o SHA-256 dos dados públicos.

Uso: `python3 solve.py --epsilon VALUE --output FILE`. Em uma solução, `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e `regimes` são gravados em JSON. Em inviabilidade, o status é `infeasible`, os mapas são vazios e os valores sem solução são `null`.
