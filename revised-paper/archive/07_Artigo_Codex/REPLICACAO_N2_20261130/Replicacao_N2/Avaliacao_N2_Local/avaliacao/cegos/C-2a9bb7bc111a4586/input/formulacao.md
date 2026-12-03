# Formulação MILP do problema público P2 v3

Fonte única de parâmetros: `shared/problema_p2_public.json`. O modelo maximiza FOPT para qualquer `epsilon_FWIT` finito informado à interface. Não usa simulação física nem dados privados.

## Variáveis e domínio

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. (q_1=79{,}5); para (i=2,…,8), (q_i) respeita exatamente os intervalos públicos. Impõe-se (sum_i q_i\le636). As variáveis auxiliares são (Q=(\sum_iq_i-600)/20), (Z=(\sum_ir_i-600)/20), os déficits (d_i), os valores das três funções PWL e as variáveis binárias descritas abaixo.

## Interpolação linear exata

Para cada função pública (f), com nós ((x_j,v_j)), cria-se, para cada segmento (j), uma binária (b_j) e uma fração (t_j):

\[
\sum_j b_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
f(x)=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Isso seleciona exatamente um segmento e interpola seus valores publicados, inclusive nos nós comuns. Não há extrapolação. A construção é aplicada a `own2_INJECT3`, `Q2` e `Z2`; os valores tabelados não são substituídos por quadráticas.

## Déficit e clipping

`own_i=(q_i-80)/20`. Cada (d_i) é a combinação linear dos termos de `layer1_deficit_models`; no poço 3, `own2` e `Q2` são os valores PWL acima. Modelos vazios dão (d_i=0) e (r_i=q_i).

Para os cinco poços com déficit variável, o limite superior público (U_i) de `deficit_bounds` é estritamente menor que o menor (q_i) de seu domínio: respectivamente 2,244 < 79,5; 3,842 < 59,5; 5,583 < 59,5; 5,145 < 59,5; 5,890 < 59,5 para poços 1, 3, 6, 7 e 8. Portanto (d_i<q_i) em todo o domínio e a identidade pública (r_i=q_i-\operatorname{clip}(d_i,0,q_i)) equivale exatamente a (r_i=q_i-\max(d_i,0)).

Com (L_i,U_i) de `deficit_bounds`, (s_i=\max(d_i,0)) é representado por uma binária (h_i):

\[
s_i\ge0,\quad s_i\ge d_i,\quad s_i\le U_ih_i,\quad
s_i\le d_i-L_i(1-h_i),\quad r_i=q_i-s_i.
\]

Os limites (L_i,U_i) servem **somente** às constantes Big-M. Eles não são adicionados como restrições diretas sobre (d_i). `realized_bounds` também não é imposto.

## Objetivo e restrição parametrizada

(R=\sum_i r_i), (Z=(R-600)/20). `FOPT` é exatamente o intercepto público mais (\sum_i\beta_i(r_i-80)/20+\beta_{Z2}\operatorname{PWL}_{Z2}(Z)). `FWIT` é o intercepto público mais (\beta_Z Z). O objetivo é `max FOPT`, com `FWIT <= epsilon_FWIT`.

## Extensão experimental pública

Para (i\in\{6,7,8\}), a binária (y_i) satisfaz (q_i\le90+(u_i-90)y_i) e (q_i\ge l_i+(90-l_i)y_i), onde ([l_i,u_i]) é o domínio público. Assim, (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90); ambos podem ocorrer em (q_i=90). Impõem-se (\sum_i y_i\le2) e (q_6+q_7+q_8\le300). Estas são as únicas restrições adicionais, expressamente incluídas em `experimental_extension`.

WBHP de 420 bar permanece validação externa e não é uma restrição do MILP. `solver_gap` refere-se ao MILP formulado, não a um ótimo físico do reservatório.

## Implementação e verificação

`solve.py` lê o JSON público, constrói o MILP com `scipy.optimize.milp`/HiGHS, e escreve o contrato JSON. `model.json` registra as variáveis, coeficientes e limites de cada linha para a instância representativa P4; a linha `epsilon_FWIT` é a única linha cujo lado direito muda com `--epsilon`. `B/public_tdd.py` foi executado antes da implementação (falha por ausência de `solve.py`) e após a implementação (passou nas cinco políticas). Os resultados e o vínculo R01–R04 constam de `evidence.json`.
