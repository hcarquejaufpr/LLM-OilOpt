# Formulação MILP pública P2 v3

O modelo usa apenas `shared/problema_p2_public.json`. Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit, (t_i=\operatorname{clip}(d_i,0,q_i)) e (r_i=q_i-t_i). A função objetivo é maximizar FOPT, sujeita a (\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}).

## Domínio e restrições

* (q_1=79{,}5). Os demais (q_i) obedecem exatamente aos intervalos `decision_variables.domains`.
* (\sum_i q_i\le636).
* (Q=(\sum_iq_i-600)/20), (R=\sum_i r_i), (Z=(R-600)/20).
* Extensão experimental: para (i\in\{6,7,8\}), (y_i\in\{0,1\}), (q_i\le90+(u_i-90)y_i), (q_i\ge l_i+(90-l_i)y_i), (\sum_i y_i\le2) e (q_6+q_7+q_8\le300). Em (q_i=90), qualquer valor binário é permitido.

## Interpolação linear exata

Para cada gráfico público com nós ((x_j,v_j)), há uma binária (b_j) e uma fração (h_j) por segmento consecutivo: (\sum_j b_j=1), (0\le h_j\le b_j), (x=\sum_j[x_jb_j+(x_{j+1}-x_j)h_j]) e (v=\sum_j[v_jb_j+(v_{j+1}-v_j)h_j]). Assim, apenas um segmento participa e os valores entre nós são interpolados linearmente, sem extrapolação. Esta construção é usada separadamente para `own2_INJECT3`, `Q2` e `Z2`. Os valores publicados são usados como dados do gráfico; nenhuma função quadrática os substitui.

## Déficit e recorte

Os déficits seguem os coeficientes de `layer1_deficit_models`: (d_i=\alpha_i+\beta_i(q_i-80)/20+\gamma_i Q), com os termos (\delta_3\operatorname{PWL}_{own2}((q_3-80)/20)+\eta_3\operatorname{PWL}_{Q2}(Q)) apenas no poço 3. Modelo vazio significa (d_i=0).

Os limites auxiliares publicados asseguram (d_i<q_i) em todo o domínio solicitado: o maior limite superior de déficit é (5{,}8892), enquanto o menor limite inferior de (q_i) é (34{,}5). Portanto (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)) em todos os pontos admissíveis. Para cada déficit não trivial, (L_i,U_i) vêm de `deficit_bounds`, alargados em (10^{-8}) apenas para arredondamento. Com (a_i\in\{0,1\}):

* (t_i\ge0), (t_i\ge d_i);
* (t_i\le U_i a_i);
* (t_i\le d_i-L_i(1-a_i));
* (r_i=q_i-t_i).

Isso representa exatamente o recorte no conjunto admissível. `deficit_bounds` e `realized_bounds` não são restrições de viabilidade sobre (d_i) ou (r_i); o segundo conjunto nem é usado na construção.

## Funções finais

Com (z_2=\operatorname{PWL}_{Z2}(Z)), as equações de FOPT e FWIT usam literalmente os interceptos e coeficientes de `layer2`:

\[
\mathrm{FOPT}=\alpha_F+\sum_{i=1}^8\beta_i(r_i-80)/20+\beta_{Z2}z_2,
\qquad
\mathrm{FWIT}=\alpha_W+\beta_Z Z.
\]

WBHP de 420 bar pertence exclusivamente à validação física externa e não entra no MILP. O `solver_gap` certifica a otimização do MILP formulado, não uma otimização física do reservatório.

## Execução

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, nesta instância com extensão experimental, `regimes`. O solver é HiGHS via `scipy.optimize.milp`; tolerâncias de ponto flutuante se aplicam à solução numérica.
