# Formulação MILP do problema P2 público

Fonte única: `shared/problema_p2_public.json` (schema `p2-public-problem-v3-semantic-closed`). O modelo maximiza FOPT para o parâmetro fornecido `epsilon_FWIT`. Todas as igualdades abaixo usam os coeficientes e nós do JSON, sem substituir a interpolação por quadráticas.

## Variáveis e domínio

Para cada poço (i\in\{1,\ldots,8\}), (q_i\) é a vazão solicitada, (d_i\) o déficit calculado e (r_i\) a vazão realizada. (q_1=79{,}5\); os demais (q_i\) têm os intervalos em `decision_variables.domains`. Impõe-se \(\sum_i q_i\leq636\). As variáveis (r_i\in[0,U_i]\), onde (U_i\) é o limite superior público de (q_i\), usam apenas limites inerentes a \(r_i=q_i-\operatorname{clip}(d_i,0,q_i)\).

As características são \(Q=(\sum_iq_i-600)/20\), \(\operatorname{own}_i=(q_i-80)/20\), \(R=\sum_i r_i\), \(Z=(R-600)/20\) e \(\operatorname{real}_i=(r_i-80)/20\).

## Interpolação linear exata

Cada função pública (f\in\{\mathrm{own2\_INJECT3},Q2,Z2\}\) tem nós \((x_j,v_j)\). Para cada segmento consecutivo, o modelo cria (b_j\in\{0,1\}\) e (t_j\in[0,1]\), com

\[
\sum_jb_j=1,\quad 0\leq t_j\leq b_j,\quad
x=\sum_j\bigl(x_jb_j+(x_{j+1}-x_j)t_j\bigr),\quad
f(x)=\sum_j\bigl(v_jb_j+(v_{j+1}-v_j)t_j\bigr).
\]

Assim, exatamente um segmento é ativo e a função coincide com a interpolação entre seus nós, inclusive nos pontos de quebra. O modelo não extrapola.

## Déficit e clipping

Para cada poço, (d_i\) é a expressão afim de `layer1_deficit_models`: intercepto, coeficientes de `own` e `Q` e, quando presentes, coeficientes dos valores PWL `own2_INJECT3` e `Q2`. Campos ausentes têm coeficiente zero.

Três binárias (c_i^-,c_i^0,c_i^+\) somam um. As implicações abaixo definem a união exata dos três ramos de \(r_i=q_i-\operatorname{clip}(d_i,0,q_i)\):

| Binária ativa | Condição | Igualdade |
|---|---|---|
| (c_i^-\) | (d_i\leq0\) | (r_i=q_i\) |
| (c_i^0\) | (0\leq d_i\leq q_i\) | (r_i=q_i-d_i\) |
| (c_i^+\) | (d_i\geq q_i\) | (r_i=0\) |

Os ramos podem se encontrar em (d_i=0\) ou (d_i=q_i\) sem alterar (r_i\). As implicações são linearizadas por Big-M calculados dos intervalos públicos de (q_i\), dos limites inerentes (0\leq r_i\leq U_i\) e dos intervalos auxiliares `deficit_bounds`. Estes últimos servem **somente** ao cálculo de M: não são limites de variável nem restrições independentes. `realized_bounds` também não é imposto. Para uma expressão (a\) com limite válido ([L,U]\), a implicação (b=1\Rightarrow\ell\leq a\leq h\) é escrita (a\geq\ell-(\ell-L)(1-b)\) e (a\leq h+(U-h)(1-b)\), retirando lados infinitos. A implementação usa uma margem numérica de (10^{-9}\) nos M.

## Métricas, objetivo e parâmetro

Com os coeficientes públicos de `layer2`, o modelo impõe

\[
\mathrm{FOPT}=\beta_0+\sum_{i=1}^{8}\beta_i\operatorname{real}_i
                 +\beta_{Z2}\operatorname{PWL}_{Z2}(Z),\qquad
\mathrm{FWIT}=\gamma_0+\gamma_ZZ.
\]

Impõe-se \(\mathrm{FWIT}\leq\epsilon_{\mathrm{FWIT}}\) e maximiza-se FOPT. O objetivo é dividido por 1000 apenas para escala numérica positiva, sem mudar o argmax.

## Extensão experimental pública

Para (i\in\{6,7,8\}\), (y_i\in\{0,1\}\). Com (L_i,U_i\) do domínio e limiar (T=90\), as restrições

\[
q_i\leq T+(U_i-T)y_i,\qquad q_i\geq L_i+(T-L_i)y_i
\]

realizam exatamente (y_i=0\Rightarrow q_i\leq90\) e (y_i=1\Rightarrow q_i\geq90\), com ambas as escolhas possíveis em (q_i=90\). Também se impõem \(\sum_i y_i\leq2\) e \(q_6+q_7+q_8\leq300\). Estes limites são os da extensão pública. WBHP permanece validação externa e não aparece no MILP.

## Implementação e solução

`solve.py` monta a matriz esparsa e usa `scipy.optimize.milp` (HiGHS). A saída guarda a solução primária, o estado e o gap informado pelo solver. `status=optimal` exige término ótimo; resultados inviáveis ou interrompidos geram erro de processo, registrado como resultado experimental. A representação é exata como MILP da função PWL publicada, sujeita às tolerâncias numéricas do solver.
