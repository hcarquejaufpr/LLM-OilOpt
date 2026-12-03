# LLM-OilOpt — revised Revista Mundi companion

Candidate for `v1.1-paper`, extending preserved `v1.0-paper` and `v1.0.1`. No new release or version DOI has been published in this preparation.

## Numerical reproduction without experiments

Python >=3.10; standard library only:

```bash
python3 tools/verify_package.py
python3 tools/reproduce_frozen_results.py
```

These commands check release hashes and recompute paired counts, exact McNemar tests, exploration counts, calibration deficits, minimum-dispersion optimality identities and physical comparison differences from archived results. They do not import candidate programs, fit models, run optimizers, OPM or LLM sessions. Optional `--output FILE.json` saves the arithmetic report outside archived evidence.

## Revised manuscript audit

The supplied 24-page revised PDF has now been audited. See docs/ARTICLE_CORRESPONDENCE.md for remaining author corrections, including 666 complete simulations, Equation (14), the version DOI and retrospective N1/N2 labeling. This is a local candidate pending explicit publication approval. No new DOI has been assigned.

## Structure

- `benchmark/p2-v3/`: previously published N0 public problem, reference solver, 16 candidate artifacts and evaluation records.
- `validation/p2-v3/`: earlier physical aggregates and provenance.
- `revised-paper/archive/04_Egg_Model/`: project-authored exploratory generators and 122-record proxy dataset.
- `revised-paper/archive/03_Modelo_Reduzido/`: historical inventory and reported-time data, controlled designs, 39+12 split, refit-51 models, PWL/MILP sources and result tables.
- `revised-paper/archive/05_Experimentos_LLM/P2_COMPLEMENTAR_MUNDI/`: historical N1/N2 protocols and artifacts, strict triage, retrospective reassessments and minimum-dispersion comparison.
- `revised-paper/archive/07_Artigo_Codex/REPLICACAO_N2_20261130/`: 40-pair replication protocol, 80 checkpoints, 79 evaluated candidate sets, primary results, separate sensitivities and seven complementary OPM results.
- `revised-paper/PROVENANCE.json`: original and publication SHA-256 values and normalization record.
- `tools/`: tested portable arithmetic reproduction.
- `docs/`: dependencies, boundaries, licensing and release/Zenodo procedures.

The original research-relative tree is retained under the archive. `dados_wbhp_cenarios.csv.gz` is losslessly compressed reported-time evidence; local path metadata is normalized. No binary reservoir deck or full simulation output archive is distributed.

## Result boundaries

- Historical exploration: 669 source records, **666 complete at 3,600 days**, not 669 independent policies.
- Final model: 39 calibration +12 development cases, followed by refit on51. E3 participated in selection and is not independent final testing.
- N0 original M1: A7/8, B8/8, exact McNemar p=1.0; original M2–M4 are exploratory.
- Historical strict N1/N2 triage: 5FAIL,59inconclusive, no automatically certified global PASS. Retrospective application of the historical evaluator is separate.
- Replication N2 primary: 79 evaluated sessions/395 policy outputs; 380 without detected point violation,5with violation,10insufficient. On39complete pairs: A36/39,B38/39,p=0.625. The `historical` tolerance variant and post-unblinding recovery are separate analyses.
- Point consistency does not establish global equivalence or optimality; zero MILP gap is not physical global optimality.
- Minimum dispersion matches requested totals and original bounds, with fixed INJECT1. It does not impose epsilon or equal realized water.
- Seven complementary physical runs reached3,600days and passed pressure checks; four runs, representing P4/P5, met FWIT budgets. Physical reference policies also violate FWIT in P1–P3.

See [RESULT_BOUNDARIES.md](docs/RESULT_BOUNDARIES.md). Mappings are now public historical evidence, not an unseen blinded package for future reviewers.

## Integrity and reuse

Source artifacts were not edited. Publication copies normalize home/mount prefixes to `${PROJECT_ROOT}`,`${OPM_ROOT}`,`${OPM_BUFFER}`,`${HOME}`. Original/publication hashes are distinct and numeric fingerprints were checked. Inner historical manifests describe original bytes; top-level `SHA256SUMS` describes current publication bytes. Both previous tags remain unchanged.

Archive scripts retain historical interfaces and may need path adaptation or unavailable historical images. They are source evidence, not a promise that every executor runs directly from its archive location. The tested portable reproduction route is above. Candidate execution requires isolation.

Own code/results retain MIT. Third-party reservoir decks, includes, simulator binaries, papers, journal templates, manuscripts, machine event streams, credentials and caches are excluded. Exact physical reruns require externally authorized inputs and OPM dependencies. See [REPRODUCTION.md](docs/REPRODUCTION.md) and [REDISTRIBUTION.md](docs/REDISTRIBUTION.md).

## Citation

Existing archives: [v1.0-paper](https://github.com/hcarquejaufpr/LLM-OilOpt/releases/tag/v1.0-paper), DOI[10.5281/zenodo.23865034](https://doi.org/10.5281/zenodo.23865034); [v1.0.1](https://github.com/hcarquejaufpr/LLM-OilOpt/releases/tag/v1.0.1), DOI[10.5281/zenodo.23897265](https://doi.org/10.5281/zenodo.23897265). Concept DOI[10.5281/zenodo.23865033](https://doi.org/10.5281/zenodo.23865033). None is the DOI of this proposed new version.


## Figures, full tables and documentary additions

Figures 2/3, their generator and full S1/S2/S3 replaced tables are under revised-paper/archive/07_Artigo_Codex/REVISAO_ITEM_5_5_20261203/. Use `python3 tools/reproduce_figures.py --output-dir /tmp/llm-oilopt-figures` with requirements-figures.txt; the release tree is protected from output writes. Figure1 components are separately attributed CC BY4.0 and carry the supplied count erratum; no editable diagram source is claimed.

Five historical M1 source versions are in docs/history/m1/; curated M1/RMSE/FWIT documentary evidence is in docs/audit/. The selected temporal-cal51 extract contains48,960 reports and verifies2,708 partial-rate observations with simultaneous WBHP>=419.999bar. No physical simulation was rerun to obtain this extract.
