# Formulação MILP exata para P2 público v3

## Fonte e problema

A única instância de dados é `shared/problema_p2_public.json`. Para cada poço (i), (q_i) é a vazão solicitada e (r_i) a realizada. O modelo maximiza (FOPT), sujeito a (FWIT\le\epsilon_{FWIT}). A extensão experimental presente no arquivo público é aplicada nesta instância.

As restrições originais são (q_1=79.5), os intervalos públicos para (q_2,\ldots,q_8), e (\sum_i q_i\le636). Definem-se (Q=(\sum_iq_i-600)/20), (d_i) pela expressão pública de déficit, (r_i=q_i-\operatorname{clip}(d_i,0,q_i)), (R=\sum_ir_i) e (Z=(R-600)/20). Modelos de déficit vazios dão (d_i=0) e (r_i=q_i).

## Gráficos de interpolação

Cada função PWL pública usa todos os pares consecutivos de nós ((x_j,v_j)), sem extrapolação. Para cada segmento (j), há (b_j\in\{0,1\}) e (0\le t_j\le b_j). Impõem-se

\[
\sum_j b_j=1,\qquad
x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\qquad
v=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Esse conjunto é exatamente a união dos segmentos lineares fechados; nós compartilhados podem ter duas representações equivalentes. Ele é aplicado separadamente a `own2_INJECT3` em (own_3=(q_3-80)/20), a `Q2` em (Q), e a `Z2` em (Z). Os valores tabulados são usados literalmente, inclusive suas casas decimais. Nenhuma dessas funções é substituída por um quadrado analítico.

## Déficit e clipping

Para (i\in\{1,3,6,7,8\}), (d_i) é a combinação afim publicada de intercepto, (own_i=(q_i-80)/20), (Q) e, no poço 3, dos dois valores PWL. Não se impõem limites de déficit como restrições independentes.

Os limites auxiliares públicos (L_i\le d_i\le U_i) são usados somente para constantes válidas de Big-M. Em todos esses poços, (\max(0,U_i)<q_i^{min}). Logo (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)) em todo ponto do domínio; o ramo de saturação superior é matematicamente impossível, sem reduzir o conjunto viável. Com (a_i=\max(d_i,0)) e (h_i\in\{0,1\}), a formulação é

\[
a_i\ge0,\quad a_i\ge d_i,\quad
a_i\le d_i-L_i(1-h_i),\quad a_i\le U_i h_i,\quad
r_i=q_i-a_i.
\]

Os limites `realized_bounds` são apenas certificados auxiliares de amplitude; não são adicionados como restrições. A faixa dos nós de `Z2` cobre (Z) pelo limite auxiliar inferior publicado e por (R\le\sum q_i\le636). A faixa dos nós de `Q2` cobre (Q) pelos domínios e pela capacidade.

## Saídas e objetivo

Se (p_i=(r_i-80)/20) e (v_{Z2}=PWL_{Z2}(Z)), então

\[
FOPT=c_0+\sum_{i=1}^8 c_i p_i+c_{Z2}v_{Z2},\qquad
FWIT=w_0+w_Z Z.
\]

Todos os coeficientes (c,w) vêm literalmente do JSON público. O objetivo linear do solver minimiza (-\sum_i(c_i/20)r_i-c_{Z2}v_{Z2}); o termo constante de (FOPT) não afeta o máximo. A única restrição epsilon é (w_Z Z\le\epsilon_{FWIT}-w_0). `solve.py` recalcula (r_i,R,FOPT,FWIT) pelas funções públicas no ponto solicitado devolvido pelo solver, para emitir os valores na interface.

## Extensão experimental

Para (i\in\{6,7,8\}), (y_i\in\{0,1\}), (T=90), e limites originais (l_i,u_i):

\[
q_i\le T+(u_i-T)y_i,\qquad
q_i\ge l_i+(T-l_i)y_i,\qquad
\sum_i y_i\le2,\qquad \sum_iq_i\le300.
\]

Assim (y_i=0\Rightarrow q_i\le90), (y_i=1\Rightarrow q_i\ge90), e ambos são válidos em (q_i=90). A última soma nesta seção abrange somente os três poços experimentais. `regimes` informa os três valores binários.

Não há restrição WBHP: o limite no arquivo público é somente para validação física externa. A instância não usa arquivos privados, rede, OPM nem funções além das publicadas.

## Implementação e verificação

`solve.py` constrói a matriz esparsa MILP e chama SciPy/HiGHS. `model.json` serializa as variáveis, coeficientes e linhas produzidos pelo mesmo construtor, com a linha epsilon simbólica. `evidence.json` registra o ciclo vermelho/verde do teste público, os resultados das cinco políticas e o rastreamento de [PROVENANCE_MASKED]–[PROVENANCE_MASKED].
