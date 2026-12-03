# Formulação MILP do problema público P2

Fonte única dos parâmetros: `shared/problema_p2_public.json`. Esta formulação representa exatamente, em aritmética real, as funções lineares por partes definidas pelos nós públicos. O solver usa aritmética de ponto flutuante, sujeita às suas tolerâncias numéricas.

## Variáveis e conjunto viável

Para cada poço (i=1,\ldots,8), (q_i) é a vazão solicitada, (d_i) o déficit, (c_i) o déficit recortado e (r_i) a vazão realizada. Fixamos (q_1=79{,}5); os outros (q_i) respeitam exatamente os intervalos em `decision_variables.domains`; e (\sum_iq_i\le636). Definimos

\[
 Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
 R=\sum_ir_i,\quad Z=(R-600)/20.
\]

Cada déficit segue `layer1_deficit_models`: (d_i=a_i+b_i o_i+g_i Q), com coeficientes ausentes iguais a zero. Para INJECT3 acrescentamos (h_3 P_{\mathrm{own2}}(o_3)+k_3P_{Q2}(Q)), usando os coeficientes `own2` e `Q2`. Para os poços com modelo vazio, (d_i=0) e (r_i=q_i). Para os demais, (c_i=\max(0,d_i)) e (r_i=q_i-c_i). Isso é idêntico a (r_i=q_i-\operatorname{clip}(d_i,0,q_i)): o limite superior público válido de cada (d_i) é menor que o limite inferior do respectivo (q_i). Os intervalos `deficit_bounds` servem apenas para constantes Big-M válidas, com margem numérica de (10^{-7}); não são restrições físicas adicionais. `realized_bounds` não são impostos.

Com (L_i<0<U_i) derivados desses limites e binária (b_i), o grafo do recorte é

\[
 c_i\ge d_i,\quad c_i\ge0,\quad
 c_i\le U_i b_i,\quad c_i\le d_i-L_i(1-b_i).
\]

Se (b_i=0), segue (c_i=0) e (d_i\le0); se (b_i=1), segue (c_i=d_i\ge0). Na igualdade zero, ambos os estados são admissíveis.

## Interpolação linear exata

Para cada tabela pública (P\in\{P_{\mathrm{own2}},P_{Q2},P_{Z2}\}), com nós ((x_j,v_j)), criamos uma binária (s_j) e uma fração contínua (t_j) para cada segmento consecutivo:

\[
 \sum_js_j=1,\quad 0\le t_j\le s_j,\quad
 x=\sum_j[x_js_j+(x_{j+1}-x_j)t_j],\quad
 P(x)=\sum_j[v_js_j+(v_{j+1}-v_j)t_j].
\]

Logo, seleciona-se um único segmento e interpola-se linearmente entre seus nós. Não há extrapolação nem substituição por função quadrática. Nós compartilhados podem ser representados por qualquer segmento adjacente, com o mesmo valor.

## Segunda camada e otimização

Com os coeficientes públicos `layer2`,

\[
 FOPT=a_F+\sum_{i=1}^{8}\beta_i(r_i-80)/20+\beta_{Z2}P_{Z2}(Z),\qquad
 FWIT=a_W+\beta_Z Z.
\]

Maximizamos (FOPT) sujeito a (FWIT\le\epsilon_{FWIT}). Como (\beta_Z>0), `solve.py` impõe a forma linear equivalente (Z\le(\epsilon_{FWIT}-a_W)/\beta_Z). O termo constante de FOPT é restaurado ao reportar a solução. `solver_gap` é o gap relativo informado pelo HiGHS para este MILP.

## Extensão experimental pública

Para (i\in\{6,7,8\}), a binária (y_i) representa o regime alto. Com limite inferior (l_i), superior (u_i) e limiar (T=90), impomos

\[
 q_i\le T+(u_i-T)y_i,\qquad
 q_i\ge l_i+(T-l_i)y_i,\qquad
 \sum_{i=6}^8y_i\le2,\qquad q_6+q_7+q_8\le300.
\]

Assim, (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90); ambos são possíveis em (q_i=90). Os domínios originais continuam válidos. São restrições matemáticas experimentais especificadas no JSON, sem interpretação física nova.

WBHP é apenas validação externa e não integra o MILP. A solução global do MILP formulado não implica ótimo físico global do reservatório.
