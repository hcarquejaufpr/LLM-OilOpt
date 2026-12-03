# Formulação MILP exata do problema P2 público

Dados: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). Para cada poço \(i\), \(q_i\) é a vazão solicitada, \(d_i\) o déficit e \(r_i\) a vazão realizada. O parâmetro da execução é \(\epsilon_{FWIT}\).

## Domínio e funções

\(q_1=79.5\); os outros \(q_i\) pertencem exatamente aos intervalos em `decision_variables.domains`, e \(\sum_iq_i\le636\). Defina


\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_i r_i,\quad Z=(R-600)/20.
\]

Os déficits são precisamente as expressões de `layer1_deficit_models`, com chaves ausentes interpretadas como coeficientes zero. Em particular,

\[
d_3=a_3+b_3o_3+c_3Q+e_3\operatorname{PWL}_{own2}(o_3)
      +f_3\operatorname{PWL}_{Q2}(Q).
\]

As funções `PWL` usam os nós e valores publicados, com interpolação linear entre nós consecutivos e sem extrapolação. Os nomes `own2`, `Q2` e `Z2` identificam tabelas de interpolação; **seus valores entre nós não são quadrados analíticos**.

A realização é \(r_i=q_i-\operatorname{clip}(d_i,0,q_i)\). Os limites conservadores publicados para \(d_i\) são válidos em todo o domínio solicitado e têm máximo estritamente inferior ao menor \(q_i\) de cada poço. Logo, em todo ponto viável, \(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\). Essa igualdade permite a formulação abaixo sem restringir \(d_i\) ou \(r_i\) independentemente. Para modelos de déficit vazios, \(d_i=0\) e \(r_i=q_i\).

Sejam \(a_i\) os coeficientes publicados de `layer2.FOPT`, \(c\) o coeficiente de `Z2`, e \(u,v\) os coeficientes de `layer2.FWIT`. O problema maximiza

\[
FOPT=a_0+\sum_i a_i(r_i-80)/20+c\operatorname{PWL}_{Z2}(Z)
\]

sujeito a

\[
FWIT=u+vZ\le\epsilon_{FWIT}.
\]

`WBHP` é apenas uma validação física externa e não integra o MILP.

## Grafo exato de cada interpolação

Para nós \(x_0<\cdots<x_n\) e valores \(v_j\), introduzem-se \(\lambda_j\ge0\) e binários \(s_k\) para os segmentos \(k=0,\ldots,n-1\):

\[
\sum_k s_k=1,\quad\sum_j\lambda_j=1,\quad
x=\sum_jx_j\lambda_j,\quad y=\sum_jv_j\lambda_j,
\quad\lambda_j\le s_{j-1}+s_j.
\]

Índices de segmento fora da faixa significam zero. Assim, só os dois nós de um segmento podem ter peso positivo. Isso representa exatamente cada trecho linear, inclusive nós compartilhados, e impede extrapolação. A construção é usada separadamente para `own2_INJECT3`, `Q2` e `Z2`.

## Clipping exato

Para cada déficit não nulo, \(L_i<0<U_i\) são os limites **válidos** de `deficit_bounds`; \(t_i=\max(d_i,0)\), e \(h_i\in\{0,1\}\). Impõem-se

\[
t_i\ge0,\quad t_i\ge d_i,\quad
t_i\le d_i-L_i(1-h_i),\quad t_i\le U_i h_i,
\quad r_i=q_i-t_i.
\]

Se \(h_i=0\), resulta \(t_i=0,d_i\le0\); se \(h_i=1\), resulta \(t_i=d_i,d_i\ge0\). Os valores \(L_i,U_i\) apenas justificam constantes Big-M; não aparecem como restrições autônomas sobre déficits. `realized_bounds` tampouco são restrições. Os limites dos nós PWL fazem parte do domínio das funções, conforme a regra pública de não extrapolação.

## Extensão experimental condicional

Se o arquivo público contiver `experimental_extension`, cada poço indicado recebe \(y_i\in\{0,1\}\) e limiar \(T\). Com limites originais \(l_i,u_i\), as implicações exatas são

\[
q_i\le T+(u_i-T)y_i,\qquad q_i\ge l_i+(T-l_i)y_i.
\]

Também se impõem a cardinalidade e capacidade de grupo especificadas na extensão. O campo `regimes` reporta os \(y_i\). Na versão pública fornecida, a extensão está ausente e essas restrições e esse campo não são criados.

## Implementação e solução

`solve.py` monta as equações e inequações em matriz esparsa e chama `scipy.optimize.milp`/HiGHS. A constante do objetivo é omitida apenas do vetor de custos e recolocada ao calcular `FOPT`. O custo é dividido por 10000, fator positivo que preserva todos os ótimos. `FWIT` é limitado por sua expressão linear equivalente. `solver_gap` é a lacuna relativa informada pelo solver. A execução só grava solução quando o solver certifica status ótimo; falhas ou inviabilidade retornam erro.
