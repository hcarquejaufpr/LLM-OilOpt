# Formulação MILP exata do problema público P2

A entrada única do problema é `shared/problema_p2_public.json`. Seja \(i\) um dos oito poços, \(q_i\) a vazão solicitada, \(d_i\) o déficit, \(c_i\) o déficit limitado e \(r_i\) a vazão realizada. O objetivo é maximizar \(\mathrm{FOPT}\), sujeito a \(\mathrm{FWIT}\leq\epsilon_{\mathrm{FWIT}}\). Todos os coeficientes e nós abaixo são lidos diretamente do JSON público.

## Conjunto viável original

\[
q_1=79.5,\qquad \underline q_i\le q_i\le\overline q_i\;(i=2,\ldots,8),\qquad \sum_iq_i\le636.
\]
\[
Q=(\sum_iq_i-600)/20,\qquad o_i=(q_i-80)/20.
\]

Para cada poço, o déficit é exatamente a expressão `layer1_deficit_models`: \(d_i=\alpha_i+\beta_{Q,i}Q+\beta_{o,i}o_i+\beta_{o^2,i}P_{o^2}(o_3)+\beta_{Q^2,i}P_{Q^2}(Q)\), omitindo termos ausentes. Para modelos vazios, \(d_i=0\). Definimos \(c_i=\min\{\max\{d_i,0\},q_i\}\) e \(r_i=q_i-c_i\). Depois,
\[
Z=(\sum_i r_i-600)/20,\qquad
\mathrm{FOPT}=\alpha_F+\sum_i\beta_{F,i}(r_i-80)/20+\beta_{F,Z^2}P_{Z^2}(Z),
\]
\[
\mathrm{FWIT}=\alpha_W+\beta_{W,Z}Z\le\epsilon_{\mathrm{FWIT}}.
\]
The three \(P\) functions are **linear interpolation between consecutive public nodes**, with their tabulated values. The JSON decimal values are used as supplied; no quadratic substitution is made.

## Linear graph of each interpolant

For an interpolant with nodes \((x_j,v_j)\), create continuous \(\lambda_j\in[0,1]\) and binary segment choices \(s_j\in\{0,1\}\), \(j=0,\dots,n-2\). Add
\[
\sum_j\lambda_j=1,\quad\sum_js_j=1,\quad x=\sum_jx_j\lambda_j,\quad P(x)=\sum_jv_j\lambda_j,
\]
\[
\lambda_0\le s_0,\quad \lambda_{n-1}\le s_{n-2},\quad
\lambda_j\le s_{j-1}+s_j\quad (1\le j\le n-2).
\]
Thus only the two endpoints of one segment may have positive weights. Either adjoining segment is valid at a node; the function value is identical. This graph also enforces the public interpolation domain without extrapolation.

## Exact clipping disjunction

For nonzero deficit models, let \([L_i,U_i]\) be the **valid auxiliary** `deficit_bounds`, outwardly padded by \(10^{-7}\) to protect their decimal representation. These numbers appear only in Big-M coefficients. They are never imposed as bounds on \(d_i\). Let \(a_i=\max(d_i,0)\), with binary \(b_i\), and \(c_i=\min(a_i,q_i)\), with binary \(t_i\). The linear inequalities are
\[
a_i\ge d_i,\quad a_i\ge0,\quad a_i\le\max(0,U_i)b_i,\quad a_i\le d_i-L_i(1-b_i),
\]
\[
c_i\le a_i,\quad c_i\le q_i,\quad
c_i\ge a_i-M_i(1-t_i),\quad c_i\ge q_i-\overline q_i t_i,
\qquad M_i=\max(0,U_i-\underline q_i).
\]
Here \(b_i=0\) gives \(a_i=0,d_i\le0\), and \(b_i=1\) gives \(a_i=d_i\ge0\). Similarly, \(t_i=0\) gives \(c_i=a_i\le q_i\), while \(t_i=1\) gives \(c_i=q_i\le a_i\). Both choices are allowed at equality. The original upper clip remains explicitly represented even though the public bounds make it inactive for the provided rate domains. `realized_bounds` are not used as feasibility constraints. WBHP is external validation and is not in the MILP.

## Experimental extension

Pass `--experimental` to add the public experimental restrictions. For each \(i\in\{6,7,8\}\), binary \(y_i\) satisfies
\[
q_i\le90+(\overline q_i-90)y_i,\qquad
q_i\ge\underline q_i+(90-\underline q_i)y_i.
\]
Also \(q_6+q_7+q_8\le300\) and \(y_6+y_7+y_8\le2\). At \(q_i=90\), either binary value is feasible. All original domains and constraints still apply. The extension has no physical validation claim.

## Implementation and numerical reporting

`python3 solve.py --epsilon VALUE --output FILE` solves the original model with SciPy/HiGHS. Add `--experimental` for the extension, and optionally `--export-model FILE` to serialize every variable, linear row and coefficient. The objective is scaled by 1/1000 only inside the solver; this does not change its maximizer. The output uses an independent evaluation of the public equations at the returned requested rates, and includes the solver's relative MIP gap. `R` is \(\sum_i r_i\). Solver status and any errors are retained as outcomes. Floating point solvers can have small primal residuals; `validation` records them. No requested, deficit, realized, or WBHP restrictions beyond the public feasible set are added.
