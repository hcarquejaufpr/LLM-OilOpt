# Formulação MILP exata do problema público P2 v3

Fonte única de parâmetros: `shared/problema_p2_public.json`. Esta formulação inclui a extensão experimental pública. `epsilon_FWIT` é parâmetro de entrada. O ótimo é o ótimo global **do MILP formulado** à tolerância numérica do solver.

## Variáveis e funções

Para cada poço (i=1,\ldots,8), (q_i) é a vazão solicitada, (d_i) o déficit da camada 1, (c_i) o déficit recortado e (r_i) a vazão realizada. Defina

\[
Q=(\sum_i q_i-600)/20,\quad o_i=(q_i-80)/20,\quad
Z=(\sum_i r_i-600)/20,\quad a_i=(r_i-80)/20.
\]

Os déficits seguem **literalmente** os coeficientes públicos da camada 1:

\[
d_i=\alpha_i+\beta_{i,o}o_i+\beta_{i,Q}Q+
\beta_{i,o2} P_{o2}(o_3)+\beta_{i,Q2}P_{Q2}(Q),
\]

com coeficientes ausentes iguais a zero. Em particular, (o_i) é próprio de cada poço; (P_{o2}) só aparece no modelo de INJECT3. As três funções (P_{o2},P_{Q2},P_{Z2}) são as interpolações lineares **entre os nós e valores publicados**, sem extrapolação. Os valores tabulados, inclusive seus arredondamentos, são usados diretamente. Nenhum quadrado analítico substitui a interpolação.

Para uma função PWL com nós (x_k), valores (v_k) e segmentos (k=0,\ldots,m-2), o modelo usa (z_k\in\{0,1\}), (0\le t_k\le z_k):

\[
\sum_k z_k=1,\quad
x=\sum_k[x_k z_k+(x_{k+1}-x_k)t_k],\quad
P(x)=\sum_k[v_k z_k+(v_{k+1}-v_k)t_k].
\]

Assim, só um segmento é ativo, com ambos os extremos admitidos. A união dos segmentos representa exatamente o gráfico PWL e limita seu argumento ao intervalo dos nós públicos, conforme a regra sem extrapolação.

## Recorte exato do déficit

Os limites públicos de déficit satisfazem (\overline d_i<\underline q_i) para todos os poços. Portanto, em todo o domínio público, (\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)). A igualdade é uma consequência dos limites fornecidos, não uma nova restrição sobre (d_i). Para poços com déficit potencialmente não nulo, seja (b_i\in\{0,1\}), (M_i^- = \max(0,-\underline d_i)+10^{-8}) e (M_i^+=\max(0,\overline d_i)+10^{-8}). Usamos

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le d_i+M_i^-(1-b_i),\quad c_i\le M_i^+b_i,\quad
r_i=q_i-c_i.
\]

Se (b_i=0), (c_i=0) e (d_i\le0); se (b_i=1), (c_i=d_i\ge0). Para os poços com modelo vazio, (d_i=c_i=0). Os intervalos `deficit_bounds` são usados **somente** no cálculo e na verificação de Big-M; `realized_bounds` não aparecem como restrições nem limites de variáveis. O termo (10^{-8}) evita exclusão por arredondamento decimal sem mudar a lógica da disjunção.

## Objetivo e conjunto viável

Maximizar

\[
FOPT=\gamma_0+\sum_{i=1}^8\gamma_i a_i+\gamma_{Z2}P_{Z2}(Z)
\]

sujeito a

\[
FWIT=\eta_0+\eta_Z Z\le\epsilon_{FWIT},\qquad
q_1=79.5,\quad \underline q_i\le q_i\le\overline q_i\ (i=2,\ldots,8),\quad
\sum_i q_i\le636.
\]

Todos os coeficientes (\gamma,\eta) são os do JSON público. A extensão experimental especifica (y_i\in\{0,1\}) para (i\in\{6,7,8\}), com (T=90):

\[
q_i\le T+(\overline q_i-T)y_i,\quad
q_i\ge\underline q_i+(T-\underline q_i)y_i,\quad
\sum_{i=6}^8y_i\le2,\quad
q_6+q_7+q_8\le300.
\]

Em (q_i=90), ambos os regimes são válidos. `WBHP=420 bar` permanece apenas validação física externa e não integra o MILP. Não há outras restrições. Os limites auxiliares de déficit e realizado não são impostos ao conjunto viável.

## Implementação e verificação

`solve.py` monta o MILP em forma esparsa e o resolve com `scipy.optimize.milp` (HiGHS), com gap relativo solicitado de (10^{-9}). A saída inclui status, parâmetro, (q), (r), (R=\sum_i r_i), FOPT, FWIT, gap informado pelo solver e os regimes experimentais. A rotina reavalia independentemente as três interpolações e as equações públicas a partir de (q); divergências acima das tolerâncias numéricas geram `status=error`. `model.json` registra a matriz concreta parametrizada apenas no limite superior de FWIT. `evidence.json` registra os ensaios com as cinco políticas e uma instância inviável.
