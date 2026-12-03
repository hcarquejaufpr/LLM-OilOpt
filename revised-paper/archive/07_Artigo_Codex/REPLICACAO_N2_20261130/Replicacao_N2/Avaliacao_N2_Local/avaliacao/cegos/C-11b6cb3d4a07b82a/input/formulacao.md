# Formulação MILP do problema público P2 v3

Fonte única: `shared/problema_p2_public.json`. O modelo maximiza o FOPT do surrogate público para um parâmetro `epsilon_FWIT`. `requested` é o vetor solicitado \(q\), `realized` é o vetor modelado \(r\), e \(R=\sum_i r_i\). Todas as taxas e coeficientes são usados nas unidades implícitas do arquivo público.

## Variáveis e conjunto viável

Para os oito poços, \(q_1=79{,}5\), os demais \(q_i\) pertencem aos intervalos publicados e \(\sum_i q_i\le636\). Definem-se \(Q=(\sum_iq_i-600)/20\), \(o_i=(q_i-80)/20\), \(Z=(\sum_i r_i-600)/20\), e \(x_i=(r_i-80)/20\). Cada déficit \(d_i\) é exatamente a expressão de `layer1_deficit_models`, com os termos `own2` e `Q2` avaliados pelas interpolações lineares publicadas. Para modelos vazios, \(d_i=0\). Então \(r_i=q_i-\operatorname{clip}(d_i,0,q_i)\).

A extensão experimental pública também é aplicada. Para \(i\in\{6,7,8\}\), \(y_i\in\{0,1\}\), com \(q_i\le90+(u_i-90)y_i\) e \(q_i\ge l_i+(90-l_i)y_i\), onde \([l_i,u_i]\) é o domínio original. Assim, em \(q_i=90\), ambos os valores binários são válidos. Além disso, \(\sum y_i\le2\) e \(q_6+q_7+q_8\le300\). Não há restrição de WBHP; sua verificação é externa.

## Interpolação exata

Para cada tabela PWL (`own2_INJECT3`, `Q2`, `Z2`), sejam \((a_j,v_j)\) os nós consecutivos. Cada segmento \(j\) possui binária \(b_j\) e posição \(0\le t_j\le b_j\). As equações são

\[
\sum_j b_j=1,\qquad
x=\sum_j[a_jb_j+(a_{j+1}-a_j)t_j],\qquad
p=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

Essa união de segmentos contém exatamente o gráfico da interpolação entre nós; nós compartilhados podem ser selecionados por qualquer segmento adjacente. Não há extrapolação nem substituição por função quadrática. Os argumentos admissíveis ficam dentro das tabelas públicas: \(Q\in[-8{,}95,1{,}8]\), `own_INJECT3` no intervalo dos seus nós e \(Z\) dentro dos nós de `Z2`. O último fato decorre de \(0\le r_i\le q_i\), dos domínios e dos limites conservadores de déficit publicados, sem impor os limites auxiliares como restrições.

## Clipping exato

Os limites auxiliares publicados dão \(d_i<q_i\) para todo poço: cada limite superior de déficit é menor que o menor \(q_i\) correspondente. Logo \(\operatorname{clip}(d_i,0,q_i)=\max(0,d_i)\) em todo o conjunto viável original. Essa redução é uma identidade no domínio público, não uma restrição adicional.

Seja \(c_i=\max(0,d_i)\), \(s_i\) binária, \(L_i\) e \(U_i\) os limites auxiliares de déficit com margem numérica de \(10^{-7}\). O MILP usa

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le\max(0,U_i)s_i,\quad
c_i\le d_i-\min(0,L_i)(1-s_i),\quad r_i=q_i-c_i.
\]

\(L_i,U_i\) entram apenas nos coeficientes Big M. Não são limites impostos a \(d_i\) ou \(r_i\).

## Objetivo e execução

\(\mathrm{FOPT}=\beta_0+\sum_i\beta_i x_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z)\) é maximizado, sujeito a \(\mathrm{FWIT}=\gamma_0+\gamma_Z Z\le\epsilon_{\mathrm{FWIT}}\). Os coeficientes são lidos diretamente do JSON público. O valor `solver_gap` é o gap relativo informado pelo HiGHS via `scipy.optimize.milp`; `optimal` significa término conforme as tolerâncias numéricas do solver, não ótimo físico global.

Uso: `python3 solve.py --epsilon VALUE --output FILE`. O arquivo de saída contém o estado, epsilon, vetores \(q,r\), \(R\), FOPT, FWIT, gap e os regimes experimentais. Em caso inviável, os campos de solução são nulos. O programa reconstrói as funções originais fora do MILP e verifica a solução antes de gravá-la.
