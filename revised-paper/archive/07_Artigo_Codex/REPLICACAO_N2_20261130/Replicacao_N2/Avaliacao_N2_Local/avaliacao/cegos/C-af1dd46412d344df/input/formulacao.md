# Formulação MILP do problema público P2 v3

Fonte única de parâmetros: `shared/problema_p2_public.json`. O problema maximiza **FOPT do surrogate**. A formulação abaixo representa as funções PWL por interpolação linear entre nós públicos, sem extrapolação.

## Variáveis e conjunto viável

Para cada poço (i=1,\ldots,8), (q_i) é a vazão solicitada, (d_i) o déficit e (r_i) a vazão realizada. Impõem-se (q_1=79{,}5), os intervalos publicados de (q_2,\ldots,q_8), e (\sum_i q_i\le636). As variáveis normalizadas satisfazem

\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad R=\sum_ir_i,\quad Z=(R-600)/20.
\]

Os déficits são exatamente as combinações afins de `intercept`, `own`, `Q`, `own2` e `Q2` de `layer1_deficit_models`. Os termos `own2` (somente INJECT3) e `Q2` são os valores **interpolados** nas tabelas públicas, não quadrados analíticos. A relação de realização é (r_i=q_i-\operatorname{clip}(d_i,0,q_i)).

Os limites auxiliares publicados para cada déficit têm limite superior estritamente menor que o menor (q_i) do respectivo poço. Logo, em todo ponto viável, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). Essa identidade deriva da especificação; não impõe `deficit_bounds` nem `realized_bounds` como restrições. Para poços de déficit nulo, (r_i=q_i). Para os demais, introduz-se (h_i=\max(d_i,0)) e binária (b_i), usando os limites auxiliares válidos (L_i\le d_i\le U_i):

\[
 h_i\ge0,\quad h_i\ge d_i,\quad
 h_i\le d_i-L_i(1-b_i),\quad h_i\le U_i b_i,
 \quad r_i=q_i-h_i,\quad b_i\in\{0,1\}.
\]

Essas desigualdades representam exatamente os dois ramos do máximo. (L_i,U_i) aparecem apenas como coeficientes Big-M; não há linhas (L_i\le d_i\le U_i) no modelo.

## Interpolação PWL exata

Para cada tabela pública (f) de nós ((x_j,v_j)), um segmento (j=0,\ldots,n-2) é escolhido por (s_j\in\{0,1\}), com fração (0\le t_j\le s_j) e (\sum_js_j=1). As igualdades são

\[
 x=\sum_j[x_js_j+(x_{j+1}-x_j)t_j],\qquad
 f(x)=\sum_j[v_js_j+(v_{j+1}-v_j)t_j].
\]

Aplica-se independentemente a `own2_INJECT3`, `Q2` e `Z2`. A continuidade nos nós permite escolher qualquer segmento adjacente sem mudar o valor da função. A construção restringe o argumento aos nós extremos exatamente como a regra pública de não extrapolação.

## Segunda camada e objetivo

\[
 \mathrm{FOPT}=\alpha_F+\sum_{i=1}^8\beta_i(r_i-80)/20+\beta_{Z2}\,\mathrm{PWL}_{Z2}(Z),
 \qquad \mathrm{FWIT}=\alpha_W+\beta_Z Z.
\]

Todos os coeficientes são lidos de `layer2`. Maximiza-se FOPT sujeito a (\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}), além das relações acima.

## Extensão experimental pública

Para INJECT6, INJECT7 e INJECT8, a binária (y_i) identifica o regime. Com limiares (T=90), limites originais (\ell_i,u_i), valem

\[
 q_i\le T+(u_i-T)y_i,\qquad q_i\ge\ell_i+(T-\ell_i)y_i,
 \qquad \sum_i y_i\le2,\qquad \sum_i q_i\le300.
\]

As duas escolhas são admitidas em (q_i=T). Estas são as únicas restrições adicionais, porque constam de `experimental_extension`. WBHP permanece validação externa. O gap relatado é o do solver para este MILP, sujeito às tolerâncias numéricas do HiGHS; não certifica ótimo físico do reservatório.
