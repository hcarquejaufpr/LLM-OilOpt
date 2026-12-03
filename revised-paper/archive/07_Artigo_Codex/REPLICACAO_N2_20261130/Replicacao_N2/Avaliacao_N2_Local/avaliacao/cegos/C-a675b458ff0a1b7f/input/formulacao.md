# Public P2 v3 MILP formulation

The sole source of scientific coefficients and nodes is `shared/problema_p2_public.json`. `solve.py` maximizes the public FOPT surrogate for a supplied `epsilon_FWIT`. The optional experimental extension **is present** in that file, so its regime and group restrictions are included. WBHP is external validation and is absent from the MILP.

## Variables and original feasible set

For each well \(i\), \(q_i\) is requested injection and \(r_i\) is realized injection. Fix \(q_1=79.5\); use exactly the public intervals for \(q_2,\ldots,q_8\); impose \(\sum_i q_i\le636\). Define

\[
 Q=(\sum_iq_i-600)/20,\quad o_3=(q_3-80)/20,\quad
 Z=(\sum_ir_i-600)/20,\quad R=\sum_ir_i.
\]

Each deficit \(d_i\) uses the public layer 1 coefficients with \(Q\), \(o_i=(q_i-80)/20\), and **interpolated** `own2_INJECT3` and `Q2` values. Empty deficit models yield \(d_i=0\). Realization is exactly \(r_i=q_i-\operatorname{clip}(d_i,0,q_i)\).

The public upper bounds on all nonzero deficits are smaller than each corresponding well's minimum requested rate. Therefore \(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\) throughout the original domain. For each nonzero deficit introduce \(p_i\ge0\) and binary \(s_i\), with public valid interval \([L_i,U_i]\):

\[
 p_i\ge d_i,\qquad p_i\le U_i s_i,\qquad
 p_i\le d_i-L_i(1-s_i),\qquad r_i=q_i-p_i.
\]

These are an exact graph formulation of \(p_i=\max(d_i,0)\). The supplied deficit bounds serve only as valid Big-M constants; they are not separate constraints on deficits. No realized bounds are imposed.

## Exact piecewise interpolation

For each of the three public PWL functions, let its consecutive nodes and values be \((x_j,v_j)\), \(j=0,\ldots,n\). For every segment \(j<n\), introduce binary \(b_j\) and continuous \(t_j\):

\[
 \sum_j b_j=1,\quad 0\le t_j\le b_j,\quad
 x=\sum_j[x_jb_j+(x_{j+1}-x_j)t_j],\quad
 f=\sum_j[v_jb_j+(v_{j+1}-v_j)t_j].
\]

This represents exactly the graph obtained by linear interpolation between consecutive public nodes, including shared endpoints. It does not use \(x^2\), extrapolation, or a convex relaxation. Its arguments are \(o_3\), \(Q\), and \(Z\), respectively.

## Layer 2 and epsilon constraint

Use the coefficients in the public JSON, with \(u_i=(r_i-80)/20\):

\[
 FOPT=\beta_0+\sum_{i=1}^8\beta_i u_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
 \qquad FWIT=\gamma_0+\gamma_Z Z.
\]

Maximize \(FOPT\) subject to \(FWIT\le\epsilon_{FWIT}\). The implementation drops only the objective's constant term during optimization and restores it in the reported value.

## Experimental regime extension

For \(i\in\{6,7,8\}\), let \(y_i\in\{0,1\}\), \(\ell_i\) and \(u_i\) be the public requested-rate endpoints. Impose

\[
 q_i\le90+(u_i-90)y_i,\qquad
 q_i\ge\ell_i+(90-\ell_i)y_i,\qquad
 \sum_{i=6}^8q_i\le300,\qquad \sum_{i=6}^8y_i\le2.
\]

Both values of \(y_i\) are feasible when \(q_i=90\), as specified. All original requested-rate domains remain in force. These are mathematical experimental restrictions, not physical claims.

## Computation and interpretation

Run `python3 solve.py --epsilon VALUE --output FILE`. The implementation uses SciPy's HiGHS MILP interface. `solver_gap` is HiGHS' reported relative MIP gap. `optimal` refers to the formulated MILP with exact public interpolation; it does not imply a physical global optimum. `R` is total realized injection. For infeasible or failed solves, unavailable numerical output fields are `null`.
