# Formulação MILP exata do problema público P2

Fonte única: `shared/problema_p2_public.json`. A instância é parametrizada por `epsilon_FWIT` e inclui a extensão experimental de regimes presente nessa fonte. O arquivo `model.json` contém a matriz completa, com a cota da linha `epsilon_FWIT` representada simbolicamente.

## Variáveis e domínio

Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. Fixa-se (q_1=79{,}5); os outros (q_i) usam exatamente os intervalos públicos. Impõe-se (∑_i q_i\le636). Definem-se (Q=(∑_iq_i-600)/20), (o_i=(q_i-80)/20), (R=∑_ir_i) e (Z=(R-600)/20).

## Interpolação linear exata

Para cada tabela pública (f) (`own2_INJECT3`, `Q2`, `Z2`) com nós ((x_j,v_j)), introduzem-se binárias (b_j) e frações contínuas (t_j), uma por segmento consecutivo:

\[
\sum_j b_j=1,\qquad 0\le t_j\le b_j,\qquad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\qquad
f(x)=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Isso é o gráfico da interpolação linear entre nós, inclusive nas extremidades compartilhadas. Não há extrapolação. Os valores tabulados são usados como fornecidos; não se substitui nenhuma tabela por uma função quadrática.

## Déficit e clipping

Para cada poço, (d_i) é a expressão linear pública em (Q), (o_i) e, no INJECT3, nos valores interpolados de `own2_INJECT3` e `Q2`. Modelos vazios têm (d_i=0) e (r_i=q_i). A definição é (r_i=q_i-\min(\max(d_i,0),q_i)).

Para os cinco déficits não nulos, a aritmética intervalar sobre os domínios públicos, a capacidade solicitada e os intervalos globais das tabelas fornece (d_i\in[L_i,U_i]), com (U_i<\min q_i). Portanto a saturação superior nunca se ativa em um ponto viável, e `clip(d_i,0,q_i)` é exatamente (c_i=\max(d_i,0)). Essa desigualdade é verificada no construtor; nenhuma cota auxiliar de déficit ou de vazão realizada é imposta como restrição independente.

Com (y_i\in\{0,1\}), (M_i^-=\max(0,-L_i)) e (M_i^+=\max(0,U_i)), a representação é

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i-d_i\le M_i^-(1-y_i),\quad c_i\le M_i^+y_i,\quad
r_i=q_i-c_i.
\]

Quando (y_i=0), essas desigualdades dão (c_i=0,d_i\le0); quando (y_i=1), dão (c_i=d_i,d_i\ge0). As constantes são conservadoras e calculadas a partir da fonte pública, sem usar conjuntos reservados.

## Camada de produção e objetivo

`Z2` é a interpolação pública avaliada em (Z). Com os coeficientes da fonte,

\[
\mathrm{FOPT}=\beta_0+\sum_{i=1}^8\beta_i(r_i-80)/20+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\qquad \mathrm{FWIT}=\gamma_0+\gamma_Z Z.
\]

Maximiza-se `FOPT` sob `FWIT <= epsilon_FWIT`.

## Extensão experimental

Para (i\in\{6,7,8\}), a binária (h_i) indica o regime alto. Se ([l_i,u_i]) é o domínio público e (T=90), as desigualdades

\[
q_i\le T+(u_i-T)h_i,\qquad q_i\ge l_i+(T-l_i)h_i
\]

permitem ambos os regimes em (q_i=T). Também se impõem \(\sum h_i\le2\) e \(q_6+q_7+q_8\le300\). Os domínios originais continuam ativos. `regimes` no resultado informa essas binárias.

Não há restrição WBHP. A condição de WBHP de 420 bar pertence somente à validação física externa. `solver_gap` é o gap relativo informado pelo solver MILP; ótimo global refere-se ao MILP formulado.

## Execução

`python3 solve.py --epsilon VALUE --output FILE`. Requer Python 3, NumPy e SciPy (`scipy.optimize.milp`/HiGHS). Uma instância inviável ou erro do solver termina com código não zero, sem fabricar solução. O JSON de saída de uma solução ótima contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e `regimes`.
