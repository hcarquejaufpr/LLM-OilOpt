# Formulação MILP exata do problema público P2

Fonte única dos dados: `shared/problema_p2_public.json` (esquema `p2-public-problem-v3-semantic-closed`). A implementação lê os coeficientes, domínios e nós desse arquivo em tempo de execução. O parâmetro de entrada é `epsilon_FWIT`.

## Variáveis e funções

Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit, (c_i) o déficit recortado e (r_i=q_i-c_i) a vazão realizada. Seja

\[
Q=(\sum_i q_i-600)/20,\quad u_i=(q_i-80)/20,\quad
R=\sum_i r_i,\quad Z=(R-600)/20,\quad v_i=(r_i-80)/20.
\]

Fixamos (q_1=79.5); os demais (q_i) seguem os domínios públicos. Impomos (\sum_iq_i\le636). Os déficits usam exatamente os coeficientes de `layer1_deficit_models`: (d_i=a_i+b_i u_i+c_iQ), com os termos adicionais (b_{3,2}\operatorname{PWL}_{own2}(u_3)+c_{3,2}\operatorname{PWL}_{Q2}(Q)) para INJECT3. Coeficientes ausentes valem zero. Assim, INJECT2, INJECT4 e INJECT5 têm déficit zero.

Para qualquer tabela pública de nós ((x_k,f_k)), introduzimos (\lambda_k\ge0), binárias (s_j) por segmento, (\sum_k\lambda_k=1), (\sum_js_j=1), (x=\sum_kx_k\lambda_k), (f=\sum_kf_k\lambda_k) e (\lambda_k\le s_{k-1}+s_k), omitindo índices inexistentes. Isso seleciona um único segmento adjacente e interpola **linearmente** seus valores, incluindo os extremos. Aplica-se às tabelas `own2_INJECT3`, `Q2` e `Z2`. Os nomes das tabelas não significam que a função quadrática contínua seja usada.

O recorte é formulado em duas etapas. Primeiro, (t_i=\max(d_i,0)) com binária (b_i) e limites públicos válidos (L_i\le d_i\le U_i) usados **somente** como constantes Big-M:

\[
t_i\ge0,\quad t_i\ge d_i,\quad
t_i\le d_i-L_i(1-b_i),\quad t_i\le U_ib_i.
\]

Depois, (c_i=\min(t_i,q_i)) com binária (h_i), e (\bar q_i) igual ao limite superior do domínio solicitado:

\[
c_i\ge0,\quad c_i\le t_i,\quad c_i\le q_i,\quad
c_i\ge t_i-U_i(1-h_i),\quad c_i\ge q_i-\bar q_i h_i.
\]

As desigualdades obrigam exatamente (c_i=\operatorname{clip}(d_i,0,q_i)). Os `deficit_bounds` não são impostos a (d_i); `realized_bounds` não são impostos a (r_i). Os limites inferiores e superiores dos argumentos PWL são cobertos pelos nós públicos: (Q\in[-8.95,1.8]), (u_3\in[-1.025,3.0125]), e (Z\in[-10.085089006201,1.8]) segundo os limites auxiliares válidos para (r_i) e a capacidade. A seleção de segmentos, portanto, não elimina pontos do conjunto viável original.

## Objetivo e restrições restantes

Com os coeficientes públicos da segunda camada:

\[
\max FOPT = a_F+\sum_i\beta_i v_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\qquad FWIT=a_W+\beta_ZZ,\qquad FWIT\le\epsilon_{FWIT}.
\]

Para INJECT6, INJECT7 e INJECT8, a extensão experimental usa binárias (y_i), limiar 90 e limites de domínio (\underline q_i,\bar q_i):

\[
q_i\ge\underline q_i+(90-\underline q_i)y_i,\quad
q_i\le90+(\bar q_i-90)y_i,\quad
\sum_i y_i\le2,\quad\sum_iq_i\le300.
\]

No limiar, ambos os valores binários são permitidos. A capacidade de 300 envolve somente os três poços da extensão. Não há restrição WBHP: sua verificação é externa conforme o arquivo público.

## Solução e saída

`python3 solve.py --epsilon VALUE --output FILE` maximiza o objetivo via `scipy.optimize.milp` (HiGHS). A saída ótima inclui `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e `regimes`. `solver_gap` é o limite de gap relativo informado pelo resolvedor. Para inviabilidade ou erro sem solução, o programa grava `status`, `epsilon_FWIT` e a mensagem do resolvedor, retornando código não zero; quantidades de uma solução inexistente não são inventadas.
