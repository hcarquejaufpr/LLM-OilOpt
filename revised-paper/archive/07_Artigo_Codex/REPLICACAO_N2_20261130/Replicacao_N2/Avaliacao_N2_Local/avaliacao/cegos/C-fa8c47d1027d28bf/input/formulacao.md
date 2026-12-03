# Formulação MILP exata do problema público P2

Fonte única dos parâmetros: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). O modelo maximiza o surrogate público FOPT. Não se atribui a esse objetivo a interpretação de ótimo físico global.

## Variáveis e conjunto viável

Para cada poço (i\in\{1,\ldots,8\}), (q_i) é a vazão solicitada e (r_i) a realizada. (q_1=79{,}5); os demais (q_i) pertencem aos intervalos fechados de `decision_variables.domains`. Vale (\sum_iq_i\le636). Defina

\[
 Q=(\sum_iq_i-600)/20,\qquad o_i=(q_i-80)/20,
 \qquad R=\sum_ir_i,\qquad Z=(R-600)/20.
\]

Os déficits são exatamente os modelos `layer1_deficit_models`: intercepto mais coeficientes de (o_i) e (Q), quando presentes. Para INJECT3 somam-se (\beta_{o^2}P_{o^2}(o_3)+\beta_{Q^2}P_{Q^2}(Q)\). Um objeto vazio significa déficit identicamente zero. Os símbolos (P_{o^2}) e (P_{Q^2}) designam **interpolação linear dos nós e valores públicos**, e não quadrados analíticos.

A regra física codificada é (r_i=q_i-\operatorname{clip}(d_i,0,q_i)\). Para cada poço com déficit variável, o limite superior público (U_i) satisfaz (U_i<\min q_i). Esses limites são válidos sobre todo o domínio público; logo o corte superior nunca é ativado e (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\) em todo ponto viável. Essa simplificação algébrica **não restringe (d_i)**. Com (L_i\le d_i\le U_i) como limites globais certificados no arquivo público, variável (c_i\ge0) e binária (b_i), o grafo exato é:

\[
 c_i\ge d_i,\quad c_i\le U_i b_i,\quad
 c_i\le d_i-L_i(1-b_i),\quad r_i=q_i-c_i.
\]

Quando (b_i=0), as equações implicam (d_i\le0,c_i=0); quando (b_i=1), implicam (d_i\ge0,c_i=d_i). Para déficits identicamente nulos, (r_i=q_i). `deficit_bounds` serve somente para os coeficientes Big-M e para provar a inatividade do corte superior. `realized_bounds` não é imposto como restrição.

## Grafo exato de cada interpolação

Para cada tabela pública (P), com nós ((x_j,v_j)), há variáveis (\lambda_j\ge0) e segmentos binários (s_k), com

\[
 \sum_j\lambda_j=1,\quad \sum_ks_k=1,\quad
 x=\sum_jx_j\lambda_j,\quad P(x)=\sum_jv_j\lambda_j,
 \quad \lambda_j\le s_{j-1}+s_j.
\]

Os termos de segmento inexistentes nos extremos são omitidos. Assim só os dois extremos de um mesmo segmento podem ter pesos positivos. A construção é aplicada a `own2_INJECT3`, `Q2` e `Z2`, inclusive nos nós de fronteira, sem extrapolação nem substituição por funções quadráticas. Os domínios públicos de (q,Q,r) cobrem os argumentos dessas tabelas; os limites auxiliares de (r) são usados apenas nessa verificação de cobertura.

## Objetivo e epsilon

Com os coeficientes públicos,

\[
 FOPT=\alpha_F+\sum_{i=1}^8\beta_i(r_i-80)/20+\beta_{Z2}P_{Z2}(Z),
 \qquad FWIT=\alpha_W+\beta_Z Z.
\]

O objetivo é maximizar `FOPT`, sujeito a `FWIT <= epsilon_FWIT`, com epsilon recebido na linha de comando.

## Extensão experimental pública

Como `experimental_extension` está presente, para (i\in\{6,7,8\}) há binária (y_i). Com limite inferior público (l_i), superior (u_i) e limiar (t=90), impõe-se

\[
 q_i\le t+(u_i-t)y_i,\qquad q_i\ge l_i+(t-l_i)y_i,
 \qquad \sum_{i=6}^8y_i\le2,\qquad q_6+q_7+q_8\le300.
\]

A igualdade (q_i=90) admite ambos os regimes. Os domínios originais continuam válidos. Essa extensão é uma restrição matemática experimental pública, sem alegação de validação física nova.

## Saída e solução

`python3 solve.py --epsilon VALUE --output FILE` usa `scipy.optimize.milp` (HiGHS). Em solução encontrada, grava `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e `regimes`. `solver_gap` é o gap relativo MIP informado pelo solucionador; `optimal` é seu status de término, sujeito às tolerâncias numéricas do HiGHS. Em inviabilidade/erro do solucionador, grava status e diagnóstico e sai com código não zero, sem fabricar solução.

Nenhuma restrição de WBHP foi adicionada. WBHP 420 bar pertence somente à validação física externa, fora desta execução.
