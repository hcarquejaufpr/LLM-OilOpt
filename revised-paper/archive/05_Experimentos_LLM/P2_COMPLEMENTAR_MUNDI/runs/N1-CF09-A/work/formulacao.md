# Public P2 exact MILP

The source is `shared/problema_p2_public.json` (schema `p2-public-problem-v3-semantic-closed`). All coefficients and piecewise nodes below are read verbatim from that file by `solve.py`. The model maximizes FOPT for a supplied value of `epsilon_FWIT`.

## Physical variables and feasible set

For each well \(i\), \(q_i\) is the requested rate, \(d_i\) its layer 1 deficit, \(t_i=\operatorname{clip}(d_i,0,q_i)\), and \(r_i=q_i-t_i\). The only physical restrictions are

\[
q_1=79.5,\qquad q_i\in[\underline q_i,\overline q_i]\ (i=2,\ldots,8),\qquad
\sum_i q_i\le636,\qquad FWIT\le\epsilon_{FWIT}.
\]

The rate domains are exactly those in `decision_variables.domains`. The normalized arguments are \(Q=(\sum_iq_i-600)/20\), \(o_i=(q_i-80)/20\), \(Z=(\sum_ir_i-600)/20\), and \(a_i=(r_i-80)/20\). The deficit equations use the public `layer1_deficit_models` coefficients, with `own2` meaning the **piecewise linear** `own2_INJECT3` graph at \(o_3\), and `Q2` meaning the **piecewise linear** `Q2` graph at \(Q\). Empty deficit models equal zero.

\[
\begin{aligned}
d_1&=c_1+b_{1Q}Q,\\
d_3&=c_3+b_{3o}o_3+b_{3Q}Q+b_{3o2}\operatorname{PWL}_{own2}(o_3)+b_{3Q2}\operatorname{PWL}_{Q2}(Q),\\
d_i&=c_i+b_{io}o_i+b_{iQ}Q\quad(i=6,7,8),\\
d_2&=d_4=d_5=0.
\end{aligned}
\]

The layer 2 equations are exactly

\[
FOPT=c_F+\sum_{i=1}^8\beta_i a_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),\qquad
FWIT=c_W+\beta_Z Z.
\]

The objective is \(\max FOPT\). `R` in the output is \(\sum_i r_i\). The horizon is descriptive metadata; it is not an objective multiplier in the public equations.

## Exact interpolation formulation

For each public table with ordered nodes \((x_j,y_j)\), introduce \(\lambda_j\ge0\) and binary \(s_k\) for segments \(k=0,\ldots,n-2\):

\[
\sum_j\lambda_j=1,\quad \sum_ks_k=1,\quad
x=\sum_jx_j\lambda_j,\quad y=\sum_jy_j\lambda_j,\quad
\lambda_j\le s_{j-1}+s_j.
\]

Missing endpoint segment terms are zero. Thus only the two endpoints of one selected segment can carry weight, so \(y\) is precisely linear interpolation between consecutive public nodes, including at breakpoints. This is used for all three tables, with no extrapolation or quadratic replacement. The `Q` and `own_INJECT3` node intervals equal their physical argument ranges. The `Z2` node interval encloses realizable \(Z\); its lower endpoint comes from the public realized-rate bound calculation, while its upper endpoint follows from \(r_i\le q_i\) and requested capacity. The node tables therefore define values without excluding a physical decision.

## Exact clipping formulation

For wells \(i\in\{1,3,6,7,8\}\), let \(L_i,U_i\) be the public `deficit_bounds` and let \(b_i\) be binary. The public bounds certify \(L_i<0<U_i<\underline q_i\), so \(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\) throughout the physical domain. Introduce \(t_i\) with

\[
t_i\ge0,\quad t_i\ge d_i,\quad t_i\le U_i b_i,\quad
t_i\le d_i-L_i(1-b_i),\quad r_i=q_i-t_i.
\]

These are an exact disjunction: \(b_i=0\) gives \(t_i=0,d_i\le0\); \(b_i=1\) gives \(t_i=d_i,d_i\ge0\). For wells 2, 4, and 5, \(r_i=q_i\) and output regime is 0. At \(d_i=0\), either binary value is mathematically valid. Bounds on deficits and realized rates are used only to certify constants and interpolation coverage; they are not imposed as independent physical constraints. WBHP is excluded because the public file assigns it an external-validation role.

## Solver and output

`solve.py` builds a sparse SciPy/HiGHS MILP with 152 variables, including 60 binary variables, and 105 linear rows. It requests relative MIP gap \(10^{-9}\). It independently reevaluates the original public clipping and interpolation formulas before writing an incumbent. `solver_gap` is HiGHS's reported relative MIP gap. For infeasible cases, solution-valued fields are null. `regimes` is emitted only when an incumbent exists.

Run: `python3 solve.py --epsilon 1943993.810755 --output result.json`.
