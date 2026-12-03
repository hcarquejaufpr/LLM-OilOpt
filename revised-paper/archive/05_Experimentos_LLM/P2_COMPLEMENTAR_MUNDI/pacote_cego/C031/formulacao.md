# Formulação MILP exata do problema público P2

O arquivo `shared/problema_p2_public.json` é a única fonte dos parâmetros. O modelo maximiza `FOPT` para um valor fornecido de `epsilon_FWIT`. As restrições da extensão experimental são aplicadas em todas as execuções desta entrega. `R` no resultado é a soma das vazões realizadas.

## Variáveis e funções

Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit, (c_i=\operatorname{clip}(d_i,0,q_i)) e (r_i=q_i-c_i). As normalizações são

\[
Q=(\sum_i q_i-600)/20,\quad u_i=(q_i-80)/20,\quad
Z=(\sum_i r_i-600)/20,\quad v_i=(r_i-80)/20.
\]

As expressões de déficit usam exatamente os coeficientes públicos. Para `INJECT3`, os termos chamados `own2` e `Q2` são os valores interpolados nas tabelas públicas, não quadrados calculados. Os demais termos são lineares. Déficits de `INJECT2`, `INJECT4` e `INJECT5` são zero. `FOPT` e `FWIT` seguem exatamente as equações da camada 2, com o termo `Z2` de `FOPT` também interpolado na tabela pública.

## Interpolação linear exata

Para cada tabela de nós ((x_j,f_j)), existe uma binária (z_j) e uma variável (t_j\in[0,1]) para cada segmento consecutivo. A formulação é

\[
\sum_j z_j=1,\qquad 0\le t_j\le z_j,\qquad
x=\sum_j[x_j z_j+(x_{j+1}-x_j)t_j],\qquad
f=\sum_j[f_j z_j+(f_{j+1}-f_j)t_j].
\]

Portanto, apenas um segmento é ativo; os nós compartilhados podem ser representados por qualquer segmento adjacente. Não há extrapolação. Essa construção é usada separadamente para `own2_INJECT3`, `Q2` e `Z2`.

## Recorte do déficit

Os limites públicos de déficit são usados somente para obter constantes Big-M válidas, expandidas em (10^{-6}) por arredondamento decimal: (L_i=\underline d_i-10^{-6}), (U_i=\overline d_i+10^{-6}). Em todos os poços com déficit não nulo, (U_i) é menor que o limite inferior de (q_i). Assim, a parte superior de `clip(d_i,0,q_i)` nunca é atingida e (c_i=\max(0,d_i)) em todo o domínio permitido. Com a binária (b_i):

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le d_i-L_i(1-b_i),\quad c_i\le U_i b_i,\quad b_i\in\{0,1\}.
\]

Para os três déficits nulos, (r_i=q_i). Não são impostas restrições adicionais sobre (d_i) ou (r_i) a partir das tabelas auxiliares `deficit_bounds` e `realized_bounds`.

## Restrições de decisão

`INJECT1` é fixado em 79,5; os demais (q_i) têm os domínios públicos. Aplica-se (\sum_i q_i\le636) e (FWIT\le\epsilon_{FWIT}). Os limites de WBHP são externos e não entram no MILP.

Na extensão experimental, para (i\in\{6,7,8\}), há uma binária (y_i). Com limite inferior (l_i), superior (h_i) e limiar (T=90):

\[
q_i\le T+(h_i-T)y_i,\qquad
q_i\ge l_i+(T-l_i)y_i,\qquad
\sum_{i=6}^8q_i\le300,\qquad\sum_{i=6}^8y_i\le2.
\]

As duas escolhas de (y_i) são possíveis quando (q_i=T). Nenhuma validação física adicional é inferida dessas restrições experimentais.

## Solução e verificação

`python3 solve.py --epsilon VALUE --output FILE` usa o MILP do HiGHS por meio de SciPy. `solver_gap` é o gap relativo informado pelo solver. O programa reavalia os déficits, as três interpolações, `FOPT`, `FWIT`, os domínios, as capacidades e os regimes antes de reportar uma solução ótima. Em caso de inviabilidade, os campos numéricos de solução e `regimes` são `null`; erros são gravados no mesmo arquivo com `status: "error"` e uma mensagem.
