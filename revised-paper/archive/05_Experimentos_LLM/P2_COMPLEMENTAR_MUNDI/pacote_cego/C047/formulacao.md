# Formulação MILP exata do problema P2 público

## Dados e variáveis

Todos os coeficientes, nós e valores de interpolação são lidos literalmente de
`shared/problema_p2_public.json`. Seja \(W=\{1,\ldots,8\}\), com índices na ordem
`INJECT1` a `INJECT8`. As variáveis contínuas são as vazões solicitadas \(q_i\),
realizadas \(r_i\), déficits \(d_i\), perdas \(\ell_i\), as características e as
saídas. Variáveis binárias são usadas apenas para selecionar trechos de cada
interpolação, ativar a parte positiva do déficit e representar os regimes
experimentais.

\[
q_1=79.5,\quad \underline q_i\le q_i\le\overline q_i\ (i=2,\ldots,8),
\quad\sum_iq_i\le636.
\]

Os limites \(\underline q_i,\overline q_i\) são exatamente os domínios públicos.
Definimos
\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_ir_i,\quad Z=(R-600)/20,\quad v_i=(r_i-80)/20.
\]

## Interpolação linear por trechos

Para cada uma das três tabelas públicas `own2_INJECT3`, `Q2` e `Z2`, a função
\(P(x)\) tem nós \((x_j,y_j)\) em ordem crescente. Para cada trecho
\(j=0,\ldots,n-2\), introduzimos \(b_j\in\{0,1\}\) e \(t_j\ge0\), com
\(\Delta_j=x_{j+1}-x_j\) e \(s_j=(y_{j+1}-y_j)/\Delta_j\):

\[
\sum_jb_j=1,\quad 0\le t_j\le\Delta_jb_j,\quad
x=\sum_j(x_jb_j+t_j),\quad
P(x)=\sum_j(y_jb_j+s_jt_j).
\]

Isso representa exatamente o gráfico contínuo interpolado, inclusive os nós
compartilhados por dois trechos. A igualdade \(\sum b_j=1\) impede extrapolação.
Os pares argumento/saída são \((o_3,P_{o3})\), \((Q,P_Q)\) e \((Z,P_Z)\).
Os valores tabulados, mesmo quando próximos de quadrados, **não** são
substituídos por funções quadráticas.

## Déficits e realização

Para cada poço, \(d_i\) é a combinação afim indicada em
`layer1_deficit_models`, com coeficientes ausentes iguais a zero. Para o poço 3:
\[
d_3=a_3+b_3o_3+c_3Q+e_3P_{o3}+f_3P_Q.
\]
Para os demais poços com modelo não vazio, \(d_i=a_i+b_io_i+c_iQ\).
Nos poços 2, 4 e 5, \(d_i=0\) e diretamente \(r_i=q_i\).

Os limites públicos auxiliares \([L_i,U_i]\) de `deficit_bounds` certificam
\(d_i\le U_i<\underline q_i\) para cada poço com déficit. Portanto, em todo o
conjunto factível original, \(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\).
Com \(h_i\in\{0,1\}\), a representação exata é
\[
r_i=q_i-\ell_i,\quad \ell_i\ge0,\quad \ell_i\ge d_i,\quad
\ell_i\le U_ih_i,\quad
\ell_i\le d_i-L_i(1-h_i).
\]
Quando \(h_i=0\), \(\ell_i=0\) e \(d_i\le0\); quando \(h_i=1\),
\(\ell_i=d_i\ge0\). A igualdade \(d_i=0\) admite ambas as escolhas.
Os limites auxiliares de déficit e realização **não** são adicionados como
restrições de factibilidade. Somente os coeficientes \(L_i,U_i\) aparecem nas
desigualdades Big-M, e o limite superior de \(\ell_i\) é redundante.

## Segunda camada e objetivo

Com os coeficientes públicos de `layer2`,
\[
FOPT=\alpha+\sum_{i=1}^8\beta_i v_i+\gamma P_Z,\qquad
FWIT=\eta+\theta Z.
\]
Para o parâmetro de linha de comando \(\epsilon_{FWIT}\), resolvemos
\[
\max FOPT\quad\text{sujeito a}\quad FWIT\le\epsilon_{FWIT}
\]
e às equações e restrições acima.

## Extensão experimental presente no arquivo público

Para cada \(i\in\{6,7,8\}\), seja \(y_i\in\{0,1\}\), \(T=90\) e
\([\underline q_i,\overline q_i]\) o domínio original. Aplicamos
\[
q_i\le T+(\overline q_i-T)y_i,\qquad
q_i\ge\underline q_i+(T-\underline q_i)y_i,\qquad
\sum_{i=6}^8y_i\le2,\qquad
\sum_{i=6}^8q_i\le300.
\]
Assim, \(y_i=0\) implica \(q_i\le90\) e \(y_i=1\) implica \(q_i\ge90\);
ambos são válidos na igualdade. O resultado inclui `regimes`.

O limite WBHP é apenas validação física externa no arquivo público e não
participa deste MILP. O horizonte de 3600 dias também não modifica as
equações ou o objetivo públicos.

## Implementação e precisão

`solve.py` monta uma matriz linear esparsa e chama `scipy.optimize.milp`
(HiGHS), solicitando `mip_rel_gap=1e-9`. A formulação é exata como conjunto
matemático; a solução numérica fica sujeita às tolerâncias do solucionador.
Após resolver, o programa recalcula `R`, `FOPT` e `FWIT` diretamente das
funções públicas no ponto reportado e verifica a definição de cada \(r_i\).
`solver_gap` é a lacuna relativa reportada pelo solucionador. Se a instância
é inviável, o arquivo de saída registra `status: infeasible` e valores nulos
para quantidades que não existem.
