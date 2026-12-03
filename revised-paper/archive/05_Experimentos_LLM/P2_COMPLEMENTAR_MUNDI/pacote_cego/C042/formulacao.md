# Formulação MILP exata do problema P2 público

## Dados e variáveis

Todos os coeficientes, domínios, nós e valores de interpolação vêm de `shared/problema_p2_public.json`. Seja \(W=\{1,\ldots,8\}\). \(q_i\) é a vazão solicitada, \(d_i\) o déficit, \(c_i\) a parcela cortada, \(r_i\) a vazão realizada, \(Q=(\sum_i q_i-600)/20\) e \(Z=(\sum_i r_i-600)/20\).

Imponho \(q_1=79.5\), os sete intervalos públicos de \(q_i\), e \(\sum_i q_i\le636\). Para os poços com modelo de déficit vazio, \(d_i=0\) e \(r_i=q_i\). Para os demais, cada termo constante e linear do modelo público é preservado:

\[
d_i=a_i+b_i(q_i-80)/20+g_iQ
   +\mathbf1_{i=3}\{h_i P_{\mathrm{own2}}((q_3-80)/20)+k_iP_{Q2}(Q)\}.
\]

As funções \(P_{\mathrm{own2}},P_{Q2},P_{Z2}\) são as interpolações lineares *entre os nós públicos*, sem extrapolação. Os valores tabulados não são substituídos por quadráticas.

## Grafo MILP de cada função interpolada

Para nós \((x_j,v_j)\), \(j=0,\ldots,n\), crio \(b_j\in\{0,1\}\) e \(t_j\in[0,1]\) para cada segmento \(j<n\). As equações são

\[
\sum_{j<n}b_j=1,\quad 0\le t_j\le b_j,\quad
x=\sum_{j<n}\left[x_jb_j+(x_{j+1}-x_j)t_j\right],\quad
y=\sum_{j<n}\left[v_jb_j+(v_{j+1}-v_j)t_j\right].
\]

O segmento ativo determina \(x\) e \(y\) por interpolação linear exata. Nos nós adjacentes há duas codificações binárias possíveis, mas a mesma ordenada. Este grafo é usado três vezes, inclusive para o termo chamado `Z2` na fonte pública.

Os argumentos sempre estão dentro dos nós: `own_INJECT3` percorre exatamente os extremos da sua tabela; \(Q\in[-8.95,1.8]\) decorre dos domínios e da capacidade; \(Z\le Q\le1.8\) pois \(0\le c_i\le q_i\). O limite inferior de `Z2` também cobre todo ponto viável. De fato, \(S=\sum q_i\ge421\). Os limites superiores conservadores dos cinco déficits somam menos que \(22.702\), logo, se \(S\ge422\), \(R>399.298\). Se \(S<422\), então \(Q<-8.9\), o modelo público do poço 1 dá \(d_1<0\), e os quatro demais déficits positivos possíveis somam menos que \(20.459\); portanto \(R>400.541\). Em ambos os casos, \(Z>-10.0351\), acima do primeiro nó \(-10.085089006201\). Esses cálculos apenas demonstram cobertura; não são linhas do MILP.

## Corte exato

A semântica requerida é \(r_i=q_i-\operatorname{clip}(d_i,0,q_i)\). Para cada déficit não vazio, os limites auxiliares públicos certificam \(L_i\le d_i\le U_i<\min q_i\). Portanto \(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\) em todo ponto viável. Essa redução é uma identidade no conjunto viável, sem acrescentar restrições a \(d_i\), \(r_i\) ou \(q_i\).

Com \(b_i\in\{0,1\}\), o corte \(c_i\) satisfaz

\[
c_i\ge d_i,\quad c_i\ge0,\quad
c_i\le d_i-L_i(1-b_i),\quad c_i\le U_i b_i,\quad
r_i=q_i-c_i.
\]

Se \(b_i=0\), então \(c_i=0\) e \(d_i\le0\). Se \(b_i=1\), então \(c_i=d_i\ge0\). Os números \(L_i,U_i\) são usados como constantes Big-M válidas. `realized_bounds` não é usado na construção do MILP. Nenhum limite auxiliar é uma restrição adicional.

## Objetivo e parâmetro

Com os coeficientes públicos \(\alpha,\beta_i,\gamma,\delta,\eta\),

\[
FOPT=\alpha+\sum_{i=1}^8\beta_i(r_i-80)/20+\gamma P_{Z2}(Z),
\quad FWIT=\delta+\eta Z.
\]

Maximizo \(FOPT\) sujeito a \(FWIT\le\epsilon_{FWIT}\), equivalentemente \(\eta Z\le\epsilon_{FWIT}-\delta\). O vetor de custo enviado ao HiGHS é a parte variável de \(-FOPT/1000\); a constante e o fator positivo não mudam o ótimo. \(FOPT\) e \(FWIT\) reportados são recalculados diretamente das equações públicas no ponto retornado.

Quando `experimental_extension` existir nos dados, também crio \(y_i\in\{0,1\}\) para seus poços, imponho \(q_i\le T+(u_i-T)y_i\), \(q_i\ge l_i+(T-l_i)y_i\), \(\sum_i y_i\le\texttt{max_high_regimes}\) e \(\sum_iq_i\le\texttt{group_capacity}\). O arquivo público atual não contém essa extensão.

## Implementação e saída

`solve.py` constrói a matriz esparsa e chama `scipy.optimize.milp` (HiGHS), com tolerância relativa de gap \(10^{-9}\). A interface é `python3 solve.py --epsilon VALUE --output FILE`. `model.json` registra a matriz algébrica instanciada para o candidato P3; `--model-out` permite exportar outra instância. Para um ótimo, a saída inclui `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT` e `solver_gap`. Uma instância inviável recebe `status: infeasible` e valores de solução nulos.
