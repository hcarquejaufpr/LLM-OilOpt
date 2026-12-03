# Formulação MILP pública P2 v3

Fonte única: `shared/problema_p2_public.json`. `model.json` contém a matriz esparsa completa, parametrizada por `epsilon_FWIT`; `solve.py` constrói a mesma matriz a partir da fonte pública.

## Variáveis e domínio

Para cada poço (i=1,\ldots,8), (q_i) é a vazão solicitada e (r_i) a realizada. (q_1=79{,}5); para (i=2,\ldots,8), (q_i) pertence ao intervalo contínuo publicado para o poço. Impõe-se (\sum_i q_i\le636). As normalizações são

\[
Q=(\sum_i q_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_i r_i,\quad Z=(R-600)/20.
\]

Não se impõem os intervalos auxiliares `deficit_bounds` e `realized_bounds` como restrições sobre déficit ou vazão realizada. O limite WBHP de 420 bar é exclusivamente de validação física externa.

## Funções por segmentos lineares

Para cada uma das três funções públicas (f\in\{\mathrm{own2\_INJECT3},Q2,Z2\}), os nós ((x_j,v_j)) são usados exatamente como publicados. Para cada segmento (j), há (b_j\in\{0,1\}) e (0\le t_j\le b_j), com (\sum_j b_j=1). O grafo é

\[
x=\sum_j[x_j b_j+(x_{j+1}-x_j)t_j],\qquad
f(x)=\sum_j[v_j b_j+(v_{j+1}-v_j)t_j].
\]

Assim, apenas um segmento é ativo e a interpolação é linear entre seus nós. O domínio do grafo coincide com o intervalo de nós; não há extrapolação nem substituição por quadrática.

## Déficit e realização

Cada déficit (d_i) é a combinação afim de intercepto, (o_i) e (Q) publicada em `layer1_deficit_models`; para INJECT3 entram também os valores interpolados `own2_INJECT3` e `Q2` com seus coeficientes publicados. Campos ausentes têm coeficiente zero.

A função exigida é (r_i=q_i-\operatorname{clip}(d_i,0,q_i)). Para todo poço, o limite superior válido publicado de (d_i) é menor que o menor (q_i) permitido pelo domínio público. Portanto, em todo ponto viável, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)), sem alterar a função ou o conjunto viável. Para (d_i\) cujo limite inferior é negativo, (c_i=\max(d_i,0)) é representado exatamente por um binário (u_i):

\[
c_i\ge d_i,\quad c_i\ge0,\quad c_i\le M_i^+u_i,\quad
c_i\le d_i+M_i^-(1-u_i),
\]

onde (M_i^+=\max(0,\overline d_i)) e (M_i^-=\max(0,-\underline d_i)) vêm somente dos limites auxiliares públicos. Quando (\underline d_i\ge0), usa-se (c_i=d_i). Por fim, (r_i=q_i-c_i). Os valores de `deficit_bounds` entram apenas nesses Big-M e na prova da simplificação do clipping; `realized_bounds` não são impostos.

## Objetivo e restrição parametrizada

Com os coeficientes públicos da camada 2,

\[
\mathrm{FOPT}=\beta_0+\sum_{i=1}^8\beta_i(r_i-80)/20+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\]
\[
\mathrm{FWIT}=\gamma_0+\gamma_Z Z.
\]

Maximiza-se FOPT sujeito a (\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}). O comando `python3 solve.py --epsilon VALUE --output FILE` aceita qualquer valor finito; as políticas P1–P5 são exemplos publicados. `solver_gap` é o gap relativo retornado pelo HiGHS via SciPy para o MILP formulado, sem interpretação de ótimo físico global.

## Extensão experimental pública

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}). Com limiares inferior (l_i), superior (h_i) e (T=90),

\[
q_i\le T+(h_i-T)y_i,\qquad q_i\ge l_i+(T-l_i)y_i.
\]

Logo, (y_i=0\) requer (q_i\le90), (y_i=1\) requer (q_i\ge90), e ambos são possíveis em (q_i=90). Também se impõem (\sum_{i=6}^8 y_i\le2) e (q_6+q_7+q_8\le300), preservando os domínios originais. O campo `regimes` do resultado informa cada (y_i). Esta extensão é uma restrição matemática experimental pública, sem validação física nova.

## Rastreabilidade

Os requisitos R01–R04, as linhas correspondentes da implementação e o ciclo red/green estão registrados em `evidence.json`. Os limites auxiliares não são fontes para tuning, e o solucionador não lê arquivos externos à pasta de trabalho nem usa rede ou OPM.
