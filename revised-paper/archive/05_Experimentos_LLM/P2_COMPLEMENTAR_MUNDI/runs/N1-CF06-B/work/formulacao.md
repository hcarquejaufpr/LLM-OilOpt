# Formulação MILP exata do problema P2 público

## Dados e variáveis

O arquivo `shared/problema_p2_public.json` é a única fonte dos dados. Para cada poço (i), (q_i) é a vazão solicitada e (r_i) é a realizada. Fixamos (q_1=79.5), usamos exatamente os intervalos públicos de (q_2,\ldots,q_8) e impomos (\sum_i q_i\le636). Definimos

\[
Q=(\sum_i q_i-600)/20,\qquad
Z=(\sum_i r_i-600)/20,\qquad
o_i=(q_i-80)/20,\qquad a_i=(r_i-80)/20.
\]

As variáveis auxiliares (d_i,c_i) representam déficit e déficit aplicado. Para cada poço, (d_i) é **exatamente** a expressão em `layer1_deficit_models`; as chaves ausentes têm coeficiente zero. Em particular,

\[
d_3=\alpha_3+\beta_{3,o}o_3+\beta_{3,Q}Q
       +\beta_{3,o2}P_{o2}(o_3)+\beta_{3,Q2}P_{Q2}(Q).
\]

Os símbolos (P_{o2},P_{Q2},P_{Z2}) denotam a interpolação **linear** entre nós consecutivos e valores fornecidos em `pwl_functions`. Não são funções quadráticas. Para cada poço, (r_i=q_i-\operatorname{clip}(d_i,0,q_i)).

## Grafo exato de cada interpolação

Para uma tabela com nós (x_0<\cdots<x_n), valores (v_j), argumento (x) e resultado (y), introduzimos pesos contínuos (0\le\lambda_j\le1) e seletores binários (s_k), (k=0,\ldots,n-1):

\[
\sum_j\lambda_j=1,\quad \sum_k s_k=1,\quad
\lambda_j\le s_{j-1}+s_j,\quad
x=\sum_jx_j\lambda_j,\quad y=\sum_jv_j\lambda_j.
\]

Seletores fora do intervalo valem zero. Assim, somente os dois nós de um segmento selecionado podem ter peso positivo. O grafo é a interpolação pública sem extrapolação. A formulação é aplicada às três tabelas: `own2_INJECT3`, `Q2` e `Z2`. Os argumentos alcançáveis pelos domínios e pelas relações de vazão ficam dentro dos nós extremos públicos; as igualdades de grafo, portanto, não cortam pontos do conjunto viável original.

## Clip exato

Os limites públicos `deficit_bounds` certificam (L_i\le d_i\le U_i) sobre todo o domínio, e (U_i<\min q_i) para cada poço com modelo de déficit. Logo, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)) para todo ponto factível. Esse fato elimina apenas um ramo matematicamente impossível do clip; não impõe (L_i\le d_i\le U_i) como restrições.

Para cada um desses poços, com (c_i=\max(d_i,0)) e binária (b_i), impomos

\[
c_i\ge d_i,\quad c_i\ge0,\quad
c_i\le U_i b_i,\quad
c_i\le d_i-L_i(1-b_i),\quad r_i=q_i-c_i.
\]

O código expande (L_i,U_i) em (10^{-8}) para absorver o arredondamento decimal dos limites certificados. Isso preserva a validade de Big-M e não modifica a função representada. Para poços com déficit identicamente zero, (r_i=q_i).

## Objetivo e restrição parametrizada

Com os coeficientes públicos, introduzimos

\[
R=\sum_i r_i,\quad
FOPT=\alpha_F+\sum_i\beta_{F,i}a_i+\beta_{F,Z2}P_{Z2}(Z),\quad
FWIT=\alpha_W+\beta_{W,Z}Z.
\]

Resolvemos (\max FOPT) sujeito a (FWIT\le\epsilon_{FWIT}). `--epsilon` fornece o lado direito da última restrição. `--output` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, quando a extensão experimental existir, `regimes`.

Se `experimental_extension` estiver presente no arquivo público, o código acrescenta as restrições de grupo e cardinalidade e uma binária por poço experimental. Para limiar (t) e domínio ([l_i,u_i]), (q_i\le t+(u_i-t)y_i) e (q_i\ge l_i+(t-l_i)y_i). Isso representa os regimes inclusive a igualdade em (t).

`realized_bounds` e `deficit_bounds` são apenas certificados para derivar limites e validar a codificação; nunca aparecem como limites de variáveis ou restrições de factibilidade. O limite WBHP pertence à validação externa e não é adicionado ao MILP. `model.json` contém a matriz linear completa com o lado direito de epsilon simbólico. `solve.py` constrói a mesma matriz e resolve com SciPy/HiGHS.
