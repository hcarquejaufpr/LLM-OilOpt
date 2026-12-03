# Minimum-dispersion reproduction

The archived definition and PLANO_N0 give objective, constraints and saved vectors. The historical generation was an inline Python command on2026-11-29 at17:16:21UTC, using100bisection iterations on[0,200], target636 normalization within1e-5, original domains and fixedINJECT1.

`tools/minimum_dispersion_reference.py` is a new publication adapter transcribed from that procedure, not an original standalone frozen file. It was syntax-checked but not run during release preparation. The independent read-only audit verifies feasibility, total equality and the common-level KKT conditions of the archived vectors. Thus no new comparator optimization result replaces the saved evidence.

Optional future use: `python3 tools/minimum_dispersion_reference.py --problem benchmark/p2-v3/shared/problema_p2_public.json --requested-total VALUE`. This is distinct from the non-experimental default reproduction route.
