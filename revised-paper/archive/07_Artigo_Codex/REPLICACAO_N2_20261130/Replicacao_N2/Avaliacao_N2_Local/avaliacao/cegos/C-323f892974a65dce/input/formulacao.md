# Public P2 MILP formulation

Source: `shared/problema_p2_public.json` (SHA-256 recorded in `evidence.json`). The optimization is mathematical. WBHP is an external physical validation limit and is absent from this MILP.

## Decision variables and feasible set

For each `INJECTi`, let (q_i) be requested injection and (r_i) realized injection. Fix (q_1=79.5). For (i=2,\ldots,8), use exactly the lower and upper domain endpoints in the public JSON. Impose (sum_i q_i\le636). Define

\[
Q=(\sum_i q_i-600)/20,\qquad o_i=(q_i-80)/20.
\]

The public deficit expression for each well is (d_i=a_i+b_i o_i+c_i Q), taking absent coefficients as zero. For `INJECT3`, add (u_3 P_{o^2}(o_3)+v_3 P_{Q^2}(Q)), with its public coefficients. Each (P) is the **linear interpolation graph through the supplied nodes and values**; its name does not mean that a quadratic function is evaluated. Set (c_i=\operatorname{clip}(d_i,0,q_i)) and (r_i=q_i-c_i).

Define (R=\sum_i r_i), (Z=(R-600)/20), and (t_i=(r_i-80)/20). Then

\[
FOPT=\alpha_0+\sum_{i=1}^8\alpha_i t_i+\alpha_{Z2}P_{Z^2}(Z),
\qquad FWIT=\gamma_0+\gamma_Z Z.
\]

All coefficients, breakpoints, and values come directly from the public JSON. Maximize (FOPT) subject to (FWIT\le\epsilon_{FWIT}). No constraint on a deficit or realized rate is taken from the auxiliary bound tables. No WBHP constraint is included.

## Exact linear interpolation graph

For every adjacent node pair (j,j+1) of each of the three public PWL functions, introduce binary (s_j) and continuous (0\le t_j\le s_j). Impose

\[
\sum_j s_j=1,\quad x=\sum_j[x_j s_j+(x_{j+1}-x_j)t_j],\quad
y=\sum_j[y_j s_j+(y_{j+1}-y_j)t_j].
\]

This selects one closed segment and interpolates on it. Shared endpoints may select either neighboring segment and give the same value. The segment graph forbids extrapolation. The implementation uses this formulation for `own2_INJECT3`, `Q2`, and `Z2`.

## Exact clipping graph

For each well, introduce three binary cases with sum one: (n_i) for (d_i\le0,c_i=0); (m_i) for (0\le d_i\le q_i,c_i=d_i); and (h_i) for (d_i\ge q_i,c_i=q_i). Indicator implications are linearized using a valid per-well constant (M_i). If the public auxiliary deficit interval is ([d_i^-,d_i^+]) and the requested domain is ([q_i^-,q_i^+]), the implementation uses

\[
M_i=1+\max(|d_i^-|,|d_i^+|,q_i^+,q_i^+-d_i^-,d_i^+-q_i^-).
\]

The added one gives numerical slack beyond the published rounded bounds. These intervals are used only to form valid constants. They are never imposed as restrictions on (d_i). The public `realized_bounds` are also not imposed. Bounds on the auxiliary clip variable (0\le c_i\le q_i^+) and realized variable (0\le r_i\le q_i^+) follow from the clipping identity and therefore do not restrict the public feasible set.

## Experimental extension

For each of `INJECT6`, `INJECT7`, and `INJECT8`, introduce binary (y_i). With the public threshold (T=90) and domain ([L_i,U_i]), impose

\[
q_i\le T+(U_i-T)y_i,\qquad q_i\ge L_i+(T-L_i)y_i.
\]

Thus (y_i=0\Rightarrow q_i\le90), (y_i=1\Rightarrow q_i\ge90), and either value is allowed at equality. Also impose (\sum y_i\le2) and (q_6+q_7+q_8\le300). These are the public experimental restrictions; they do not represent new physical validation.

## Implementation and numerical contract

`solve.py` builds the above linear rows and binary variables, then calls SciPy/HiGHS MILP with a requested relative gap of `1e-9`. It accepts `--epsilon VALUE --output FILE`. For an optimal result it writes the requested and realized rates, (R), (FOPT), (FWIT), the solver's reported MIP gap, and experimental binary regimes. An infeasible or failed solve exits with an error, which is an experimental outcome under the supplied contract.
