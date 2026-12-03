# Formulação MILP do problema P2 público

Fonte exclusiva: `shared/problema_p2_public.json` (`p2-public-problem-v3-semantic-closed`). O parâmetro de entrada é `epsilon_FWIT`. O objetivo é maximizar FOPT. A extensão experimental presente nessa fonte integra este modelo; suas restrições são matemáticas e não constituem validação física.

## Variáveis e funções

Para cada poço (i), (q_i) é a taxa solicitada, (d_i) o déficit da camada 1, (t_i=\operatorname{clip}(d_i,0,q_i)) e (r_i=q_i-t_i). Definem-se (Q=(\sum q_i-600)/20), (R=\sum r_i), (Z=(R-600)/20), (o_3=(q_3-80)/20) e (v_i=(r_i-80)/20). Os coeficientes numéricos são lidos diretamente do JSON público, sem transcrição no código.

Cada função PWL pública (f\in\{\texttt{own2_INJECT3},\texttt{Q2},\texttt{Z2}\}) usa seus pares publicados ((x_j,y_j)). Para cada uma, há (\lambda_j\ge0) e binárias (s_j) para os intervalos: (\sum_j\lambda_j=1), (\sum_js_j=1), (x=\sum_jx_j\lambda_j), (f(x)=\sum_jy_j\lambda_j), e (\lambda_j\le s_{j-1}+s_j), omitindo índices inexistentes. Assim somente dois nós adjacentes podem receber peso. O grafo reproduz exatamente a interpolação linear publicada, sem extrapolação ou substituição quadrática.

Os déficits seguem as expressões da camada 1, com (Q), (o_3), `own2_INJECT3` e `Q2` conforme cada conjunto de coeficientes. Os modelos vazios têm (d_i=0). Os limites auxiliares publicados satisfazem (U_i<\min q_i) para todos os poços; portanto, em todo o domínio original, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). Para cada déficit não nulo, uma binária (b_i) impõe (t_i\ge d_i), (t_i\ge0), (t_i\le d_i-L_i(1-b_i)) e (t_i\le U_i b_i). Para (d_i=0), fixa-se (t_i=0). (L_i,U_i) são usados somente como constantes Big-M válidas; os campos `deficit_bounds` e `realized_bounds` não são adicionados como restrições de viabilidade.

## Restrições e objetivo

- (q_1=79{,}5); os demais (q_i) obedecem aos domínios públicos; (\sum_iq_i\le636).
- (FOPT=\alpha_F+\sum_i\beta_i v_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z)), com os coeficientes publicados; maximizar FOPT.
- (FWIT=\alpha_W+\beta_Z Z\le\epsilon_{FWIT}).
- Extensão experimental: para (i\in\{6,7,8\}), (y_i\in\{0,1\}), (q_i\le90+(u_i-90)y_i), (q_i\ge\ell_i+(90-\ell_i)y_i), (\sum_i y_i\le2) e (q_6+q_7+q_8\le300). Em (q_i=90), ambas as atribuições de (y_i) são permitidas.

Nenhuma restrição WBHP integra o MILP. `solver_gap` é a lacuna relativa reportada pelo HiGHS via SciPy; zero certifica o ótimo do MILP formulado dentro das tolerâncias do solver, não um ótimo físico do reservatório. `solve.py` recalcula as saídas pelas funções públicas e rejeita resultados com discrepância maior que (10^{-4}).
