# Reproduction procedures and dependencies

The tested non-experimental route is `python3 tools/verify_package.py` then `python3 tools/reproduce_frozen_results.py`. Python>=3.10 and no third-party packages are required. The minimum-dispersion check verifies KKT identities of saved vectors without solving a new optimization problem.

The archived N0 reference solver is `benchmark/p2-v3/evaluator_private/RESOLVER_REFERENCIA_V3.py`. Recorded dependencies: Python3.14,NumPy2.3.5,SciPy1.16.3/HiGHS. Optional future authorized reruns must use a separate `--output` file and not overwrite frozen results. No optimizer was run for this publication preparation.

Fitting code and all selected input tables are archived under `03_Modelo_Reduzido/P2_ARTIGO_20261022`. The archived coefficients and saved metrics are authoritative. Historical absolute paths are placeholders and must be deliberately adapted in a separate workspace before rerunning those scripts. No refit was performed.

N2 primary `check_output.py`: absolute qtol1e-5 Sm3/d, realized-flow tolerance1e-5 Sm3/d, volume tolerance1e-3 Sm3. The argument `rtol` names realized flow and is not relative tolerance. The controller requires returncode0 and literal `optimal`. The separate `historical` variant uses realized tolerance1e-3, volume tolerance1Sm3 and an objective/reference test.

Candidate execution is excluded from the portable route. The archived replay records identify Docker image `pilot-ab-solver:py314-scipy1181` and its digest in `avaliacao/ambiente.json`. That image is not shipped or asserted publicly retrievable. Recreating full execution requires isolation and matching dependencies. Actual model-service version is not fully recoverable; reproducing arithmetic is distinct from repeating LLM generations.

Physical reruns require an independently authorized Egg deck and includes, recorded input hashes, OPM Flow and `opm.io.ecl.ESmry`, matching horizon, pressure controls and simulator environment. No deck or simulator binary is redistributed. Reported-time WWIR averages and cumulative FWIT are different quantities.

Figure environment: NumPy2.3.5,Matplotlib3.11.2,Pillow13.0.0. Historical preliminary code records other SciPy/HiGHS versions; do not merge those environments. Dependency pins describe recorded versions; installation/full experimental replay were not performed for this release.
