# Formulação MILP pública P2 v3

Fonte exclusiva: `shared/problema_p2_public.json`. O problema maximiza FOPT para um valor fornecido de `epsilon_FWIT`. A extensão experimental de regimes consta da especificação e integra este modelo. As unidades e os coeficientes são preservados como publicados.

## Variáveis, funções e restrições

Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit, (c_i=\operatorname{clip}(d_i,0,q_i)) e (r_i=q_i-c_i). (q_1=79{,}5); os demais (q_i) pertencem aos respectivos intervalos publicados. Aplicam-se (\sum_i q_i\le636), (Q=(\sum_iq_i-600)/20), (u_i=(q_i-80)/20), (Z=(\sum_i r_i-600)/20) e (v_i=(r_i-80)/20).

Os déficits são exatamente as expressões de `layer1_deficit_models`; os campos `own2` de INJECT3 e `Q2` usam os valores **interpolados linearmente** das tabelas públicas em (u_3) e (Q). Campos ausentes têm coeficiente zero. INJECT2, INJECT4 e INJECT5 têm déficit zero.

FOPT é o intercepto publicado mais (\sum_i \beta_i v_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z)). FWIT é (2159936{,}0100392425+71980{,}73309472566Z). Impõe-se (\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}) e maximiza-se FOPT.

Na extensão experimental, para (i\in\{6,7,8\}), (y_i\in\{0,1\}), (y_i=0\Rightarrow q_i\le90), (y_i=1\Rightarrow q_i\ge90). A igualdade em 90 admite ambos os valores. Também (\sum y_i\le2) e (q_6+q_7+q_8\le300). Os domínios originais continuam válidos.

## Grafo exato da interpolação

Para cada função tabulada com nós ((x_j,f_j)), há binários (b_j) e frações contínuas (t_j) por segmento (j):

\[
\sum_j b_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
f=\sum_j[f_jb_j+(f_{j+1}-f_j)t_j].
\]

Essa união de segmentos representa o grafo de interpolação linear, inclusive os nós compartilhados. Não há extrapolação nem substituição por quadráticas.

## Clipping exato

Os limites auxiliares públicos de déficit dão (d_i\le5{,}8892<\min q_i=34{,}5) nos poços com déficit não nulo. Portanto, em todo o domínio, (\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)). Para cada um desses poços, introduz-se (z_i\in\{0,1\}) e (c_i), usando os limites públicos (L_i\le d_i\le U_i) **somente como coeficientes Big-M**:

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le d_i-L_i(1-z_i),\quad c_i\le U_i z_i,\quad r_i=q_i-c_i.
\]

Nenhum limite auxiliar de `deficit_bounds` ou `realized_bounds` é imposto como restrição adicional. `realized_bounds` não entra no modelo. O limite WBHP=420 bar pertence apenas à validação física externa.

## Implementação e certificado

`solve.py` usa `scipy.optimize.milp`/HiGHS. `model.json` exporta todas as variáveis, limites, coeficientes e linhas da matriz do MILP parametrizado; a linha `FWIT_epsilon` tem limite superior igual ao parâmetro de execução. O status `optimal` e `solver_gap` reportam a solução e o gap do MILP formulado, não um ótimo físico global. Após a solução, o programa recalcula diretamente todas as funções tabuladas, déficits, vazões realizadas, FOPT e FWIT e rejeita resíduos relevantes. `evidence.json` registra as cinco execuções nos epsilons públicos e um caso inviável.

Interface: `python3 solve.py --epsilon VALUE --output FILE`.
