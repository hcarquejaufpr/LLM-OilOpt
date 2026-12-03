# Formulação MILP do problema público P2 v3

Fonte única: `shared/problema_p2_public.json`. Esta formulação inclui a extensão experimental presente nesse arquivo.

## Variáveis e restrições originais

Para cada poço (i), (q_i) é a vazão solicitada. Fixa-se (q_1=79{,}5); para (i=2,\ldots,8), aplicam-se exatamente os domínios públicos. Impõe-se somente (\sum_i q_i\le636) sobre as vazões solicitadas. Definem-se (Q=(\sum_iq_i-600)/20) e (o_i=(q_i-80)/20).

O déficit (d_i) segue a expressão `layer1_deficit_models` pública, incluindo a interpolação linear tabulada de `own2_INJECT3` e `Q2`. Coeficientes ausentes equivalem a zero. Para INJECT2, INJECT4 e INJECT5, (d_i=0) e (r_i=q_i). Nos demais, (r_i=q_i-\operatorname{clip}(d_i,0,q_i)). Definem-se (R=\sum_i r_i), (Z=(R-600)/20), e a função tabulada `Z2` em (Z).

As funções de camada 2 são mantidas literalmente:

\[
\mathrm{FOPT}=501555.5938340376+\sum_{i=1}^8\beta_i(r_i-80)/20-167.73716538798362\,\mathrm{PWL}_{Z2}(Z),
\]

em que (\beta_i) são os oito coeficientes `r1` a `r8` do arquivo público, e

\[
\mathrm{FWIT}=2159936.0100392425+71980.73309472566 Z.
\]

Maximiza-se FOPT sujeito a (\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}).

## Interpolação exata

Para cada tabela com nós ((x_j,v_j)), uma variável binária (s_j) escolhe um único segmento e uma variável contínua (t_j) dá sua fração: (\sum_js_j=1), (0\le t_j\le s_j), (x=\sum_j[x_js_j+(x_{j+1}-x_j)t_j]), (v=\sum_j[v_js_j+(v_{j+1}-v_j)t_j]). Assim, (v) é exatamente a interpolação linear entre nós consecutivos, inclusive nas quebras. O domínio da tabela impede extrapolação. Os nós `own2_INJECT3`, `Q2` e `Z2` são copiados do arquivo público, sem função quadrática substituta.

## Clipping exato

Para cada déficit não nulo, o limite público (L_i\le d_i\le U_i) é usado **apenas** para construir Big M. Em todos esses poços, (U_i<\min q_i); logo, em todo o domínio original, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). Com (z_i\in\{0,1\}) e (c_i=\max(d_i,0)), as desigualdades são (c_i\ge0), (c_i\ge d_i), (c_i\le U_i z_i) e (c_i\le d_i-L_i(1-z_i)), seguidas de (r_i=q_i-c_i). O código verifica (L_i\le0\le U_i<\min q_i). Os limites `deficit_bounds` e `realized_bounds` **não** são adicionados como restrições de viabilidade; `realized_bounds` tampouco é necessário no modelo.

## Extensão experimental pública

Para INJECT6, INJECT7 e INJECT8, (y_i\in\{0,1\}). Usando o limite inferior (l_i) e superior (u_i) do domínio original, impõem-se (q_i\le90+(u_i-90)y_i) e (q_i\ge l_i+(90-l_i)y_i). Em (q_i=90), ambos os valores de (y_i) são permitidos. Também (\sum y_i\le2) e (q_6+q_7+q_8\le300). Não há interpretação física adicional.

## Escopo da conclusão

Um gap MILP zero certifica o ótimo global **desta formulação matemática** na tolerância do solver. Não certifica ótimo físico do reservatório. WBHP=420 bar é validação externa e não aparece no MILP.
