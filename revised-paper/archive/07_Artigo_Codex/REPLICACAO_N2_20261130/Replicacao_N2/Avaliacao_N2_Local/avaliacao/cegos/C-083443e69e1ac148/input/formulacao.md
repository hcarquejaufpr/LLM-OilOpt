# Formulação MILP pública P2

Fonte única: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). A implementação está em `solve.py`. Todos os coeficientes, nós e valores de interpolação são lidos do JSON público; `model.json` descreve a codificação. O parâmetro de cada execução é `epsilon_FWIT`.

## Variáveis e conjunto viável

Para cada poço (i=1,\ldots,8), (q_i) é a vazão solicitada, (d_i) o déficit, (c_i=\operatorname{clip}(d_i,0,q_i)) e (r_i=q_i-c_i). Fixa-se (q_1=79{,}5); os demais (q_i) obedecem exatamente aos intervalos públicos. Impõe-se (\sum_i q_i\le636). As únicas outras restrições de viabilidade de aplicação são (\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}) e a extensão experimental de regimes descrita abaixo. As igualdades seguintes definem funções auxiliares, sem modificar o conjunto viável.

Definem-se (Q=(\sum_i q_i-600)/20), (o_i=(q_i-80)/20), (R=\sum_i r_i), (Z=(R-600)/20) e (u_i=(r_i-80)/20). Cada déficit segue os coeficientes de `layer1_deficit_models`: (d_i=a_i+b_i o_i+c_i Q+e_i\operatorname{PWL}_{\mathrm{own2}}(o_3)+f_i\operatorname{PWL}_{Q2}(Q)), tomando zero para coeficientes ausentes. Os dois últimos termos só existem para INJECT3. Não se substituem as interpolações por quadráticas.

Com os coeficientes públicos, (\mathrm{FOPT}=\alpha+\sum_i\beta_i u_i+\gamma\operatorname{PWL}_{Z2}(Z)) e (\mathrm{FWIT}=\delta+\eta Z). O objetivo é maximizar FOPT.

## Gráfico exato de cada interpolação

Para nós consecutivos ((x_j,y_j)) e ((x_{j+1},y_{j+1})), criam-se (s_j\in\{0,1\}) e (t_j\in[0,1]), com (t_j\le s_j) e (\sum_j s_j=1). Impõem-se

\[
x=\sum_j[x_j s_j+(x_{j+1}-x_j)t_j],\qquad
y=\sum_j[y_j s_j+(y_{j+1}-y_j)t_j].
\]

Logo, exatamente um segmento é ativo e (y) é a interpolação linear nesse segmento. A mesma construção é usada para `own2_INJECT3`, `Q2` e `Z2`. Os nós extremos abrangem o domínio das respectivas expressões públicas; não há extrapolação.

## Corte do déficit

Os `deficit_bounds` públicos são usados somente para certificar constantes Big-M. Para cada poço, seu limite superior (U_i) é estritamente menor que o menor (q_i) permitido; o maior (U_i) é 5,8892 e o menor limite inferior de (q_i) é 34,5. Assim, em todo ponto permitido, (d_i<q_i) e a identidade pública (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)) vale exatamente. Não se adiciona uma restrição de déficit ou de vazão realizada.

Com (L_i,U_i) públicos, (b_i\in\{0,1\}) e (c_i\) auxiliar, usam-se

\[
c_i\ge d_i,\quad c_i\ge0,\quad
c_i\le\max(U_i,0)b_i,\quad
c_i\le d_i-L_i(1-b_i),\quad r_i=q_i-c_i.
\]

Para (b_i=0), resulta (c_i=0\) e (d_i\le0); para (b_i=1), resulta (c_i=d_i\) e (d_i\ge0). Os valores `realized_bounds` não entram no modelo.

## Extensão experimental pública

Para (i\in\{6,7,8\}), cria-se (y_i\in\{0,1\}). Com domínio público ([l_i,h_i]) e limiar (T=90), impõem-se

\[
q_i\le T+(h_i-T)y_i,\qquad
q_i\ge l_i+(T-l_i)y_i,\qquad
\sum_{i=6}^8y_i\le2,\qquad
\sum_{i=6}^8q_i\le300.
\]

Em (q_i=90), ambos os regimes são possíveis. A saída inclui o regime escolhido. Estas são restrições matemáticas experimentais expressas no problema público. WBHP=420 bar permanece apenas validação física externa e não integra o MILP.

## Resolução e contrato

`python3 solve.py --epsilon VALUE --output FILE` constrói o MILP e resolve com `scipy.optimize.milp` (HiGHS). O arquivo JSON contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, para esta versão pública, `regimes`. O código só grava uma solução quando o resolvedor declara ótimo; falhas terminam com erro, tratado como resultado experimental.
