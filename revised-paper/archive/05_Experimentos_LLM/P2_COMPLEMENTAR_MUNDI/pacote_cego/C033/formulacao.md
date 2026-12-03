# Formulação MILP exata do problema público P2

Fonte única dos dados: `shared/problema_p2_public.json` (esquema v3). O MILP maximiza FOPT para um valor fornecido de `epsilon_FWIT`. A palavra *exata* descreve a representação matemática das funções lineares por partes e da operação `clip`; o otimizador usa aritmética de ponto flutuante e informa sua tolerância por `solver_gap`.

## Variáveis e definições

Para cada poço (i=1,\ldots,8), (q_i) é a vazão solicitada, (d_i) o déficit calculado, (t_i=\operatorname{clip}(d_i,0,q_i)) e (r_i=q_i-t_i). Impõem-se somente (q_1=79.5), os domínios públicos de (q_2,\ldots,q_8), (\sum_iq_i\le636) e a restrição de FWIT abaixo. As definições auxiliares são

\[
Q=\frac{\sum_iq_i-600}{20},\quad
o_i=\frac{q_i-80}{20},\quad
Z=\frac{\sum_ir_i-600}{20},\quad
u_i=\frac{r_i-80}{20}.
\]

Os déficits são exatamente os modelos públicos. Termos ausentes valem zero:

\[
d_i=a_i+b_i o_i+c_i Q+e_i\operatorname{PWL}_{\mathrm{own2}}(o_3)
       +h_i\operatorname{PWL}_{Q2}(Q).
\]

Em particular, `own2_INJECT3` e `Q2` são interpolações lineares nos nós públicos. Não são os quadrados analíticos de seus argumentos. Para `INJECT2`, `INJECT4` e `INJECT5`, (d_i=0) e (r_i=q_i).

## Grafo de cada função linear por partes

Para cada função pública (f), com nós (x_0<\cdots<x_n) e valores (v_0,\ldots,v_n), introduzem-se binárias (s_j) e contínuas (w_j), (j=0,\ldots,n-1):

\[
\sum_js_j=1,\qquad 0\le w_j\le s_j,\qquad
x=\sum_j\bigl(x_js_j+(x_{j+1}-x_j)w_j\bigr),\qquad
f(x)=\sum_j\bigl(v_js_j+(v_{j+1}-v_j)w_j\bigr).
\]

Assim, um único segmento fica ativo e sua fração percorre o intervalo fechado. A construção é usada, sem extrapolação, para `own2_INJECT3`, `Q2` e `Z2`. Os intervalos dos nós cobrem todos os argumentos que podem ocorrer no conjunto viável público; por isso o grafo não exclui decisões viáveis.

## Recorte exato dos déficits

Os limites auxiliares públicos (L_i\le d_i\le U_i) são usados **somente** como constantes Big-M válidas. Para os cinco modelos de déficit não nulos, (U_i) é menor que o menor (q_i) permitido. Logo, em todo ponto viável, (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)). Com binária (y_i) e (t_i\ge0), impõem-se

\[
t_i\ge d_i,\qquad
t_i\le d_i-L_i(1-y_i),\qquad
t_i\le U_i y_i,\qquad
r_i=q_i-t_i.
\]

Se (y_i=0), então (t_i=0) e (d_i\le0); se (y_i=1), então (t_i=d_i\ge0). Em (d_i=0), ambas as escolhas binárias são válidas. Os `deficit_bounds` e `realized_bounds` não aparecem como restrições adicionais sobre (d_i) ou (r_i). O limite de WBHP também não faz parte do MILP.

## Objetivo e parâmetro

Com os coeficientes públicos de camada 2, a função objetivo e a restrição parametrizada são

\[
\max\;\mathrm{FOPT}
=A+\sum_{i=1}^8\beta_i u_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\qquad
\mathrm{FWIT}=C+\gamma Z\le\epsilon_{\mathrm{FWIT}}.
\]

Na implementação, FOPT é dividido por (10^5) e a última desigualdade é escrita como (Z\le(\epsilon_{\mathrm{FWIT}}-C)/\gamma), com (\gamma>0). Essas operações preservam objetivo e conjunto viável. O arquivo `model.json` contém a matriz linear completa instanciada para o candidato público P3; `variables` define os índices usados em `rows` e `objective`. Limites `null` significam ausência de limite.

## Execução e evidência

```bash
python3 solve.py --epsilon 1943993.810755 --output resultado.json
```

`solve.py` usa SciPy/HiGHS. O resultado fornece `status`, `epsilon_FWIT`, `requested`, `realized`, `R` (soma dos realizados), `FOPT`, `FWIT` e `solver_gap`. `regimes` mostra as binárias de recorte, inclusive zero nos três poços com déficit identicamente nulo. `verification` recalcula as funções públicas fora da matriz MILP e mede resíduos e violações numéricas. `evidence.json` registra as cinco execuções dos candidatos públicos, inclusive seus estados e resíduos. Erros de execução são serializados com `status: "error"` e a mensagem correspondente.
