# LLM-OilOpt — scientific artifacts for the revised Revista Mundi article

Release **v1.1-paper** preserves and extends v1.0-paper and v1.0.1. Historical results, documentary corrections and later analyses remain separately identified. The manuscript itself is not distributed.

## Reproduction without new experiments

Python >= 3.10, standard library only:

```bash
python3 tools/verify_package.py
python3 tools/reproduce_frozen_results.py
```

These tools verify hashes and recompute aggregate counts, exact tests, percentages, saved-vector KKT identities and temporal association. They do not execute candidate programs, fit models, run an optimizer, OPM Flow or an LLM.

For Figures 2/3 and their full tables, use the optional recorded environment in requirements-figures.txt:

```bash
python3 tools/reproduce_figures.py --output-dir /tmp/llm-oilopt-figures
```

Output must be outside the release tree. Rendering was verified with NumPy 2.3.5, Matplotlib 3.11.2 and Pillow 13.0.0: 118 checks passed, PNG pixels and complete CSV tables matched. This is not integral experimental replay or a promise of byte-identical PDF/SVG output across environments.

## Structure

- **benchmark/p2-v3/**: original N0 problem, reference, 16 candidate artifacts and evaluation records.
- **validation/p2-v3/**: original physical aggregates and provenance.
- **revised-paper/archive/**: exploratory data/code; model inputs, coefficients and mathematical specifications; N0/N1/N2; N2 replication; primary assessments; separate retrospective and sensitivity analyses; physical results and minimum-dispersion comparisons.
- **revised-paper/archive/07_Artigo_Codex/REVISAO_ITEM_5_5_20261203/**: Figures 2/3, generator and full S1/S2/S3 tables, including the original tables formerly presented as Tables 5/6 and complete well allocations.
- **revised-paper/temporal-cal51/**: 48,960 selected temporal reports supporting 2,708 partial-rate/pressure observations, extracted from existing outputs without simulation.
- **docs/history/m1/**: five historical evaluator source versions, with original and publication hashes.
- **docs/audit/**: M1 chronology and marker evidence, RMSE correction, FWIT paired summaries, audit reports and claim/evidence matrices.
- **revised-paper/FILE_INVENTORY.csv**, **PROVENANCE.json** and **SHA256SUMS**: file inventory, source/publication provenance and complete current-tree integrity.

## Scientific boundaries

- Exploration: 669 source records, 666 complete at 3,600 days.
- Model: 39 calibration plus 12 development cases, followed by refit on 51. E3 is not independent final testing. FOPT RMSE 211.5 is development end-to-end; 159.6 is refit-oracle. Reference policies lie outside the full calibration convex hull.
- Original N0 M1: A 7/8, B 8/8, exact McNemar p = 1.0. N1/N2 rates from retrospective application of the historical procedure remain separate from strict triage: 5 FAIL, 59 inconclusive. The instrument was adapted on N0 and two B markers were exposed; freeze before formal map opening does not establish complete blinding.
- N0 M3 FWIT: five signs favor A, one favors B and one is tied (p = 0.21875); MAE medians are equal and the mean favors B.
- Replication: 79 completed sessions and 395 policy outputs; primary assessment found 380 without a detected point violation, 5 violations and 10 insufficient. In 39 complete pairs: A 36/39, B 38/39, p = 0.625. Later recoveries, sensitivities and 390 reference-objective matches are separate; no global formulation equivalence or integral autonomous historical reclassifier is claimed.
- Physical FWIT budgets are exceeded in P1–P3 even for reference policies. Seven complementary runs completed the horizon and respected pressure; four runs, representing P4/P5, met FWIT budgets. Minimum dispersion preserves requested total, not equal realized water or universal epsilon feasibility.

No statistical superiority, isolated causal SDD/TDD effect, physical global optimum or integral LLM reproducibility is claimed. See docs/RESULT_BOUNDARIES.md and docs/REPRODUCTION.md.

## Rights, integrity and citation

Original experimental sources are unchanged. Source and publication hashes distinguish copies with normalized personal paths. Inner historical manifests describe original bytes; the top manifest describes current publication bytes. Credentials, private databases/event streams, corporate data, third-party decks/includes, simulator binaries, journal templates and manuscripts are excluded.

Project code/results and author-created Figures 2/3 retain MIT. Figure 1 components are separately attributed CC BY 4.0 and retain the supplied diagram's documented count erratum. MIT does not authorize redistribution of external Egg inputs; see docs/EGG_MODEL_PROVENANCE.md and docs/REDISTRIBUTION.md.

Cite this release and its confirmed Zenodo archive. Historical version identifiers remain specific to their earlier artifacts: v1.0-paper DOI 10.5281/zenodo.23865034; v1.0.1 DOI 10.5281/zenodo.23897265. The project concept DOI is 10.5281/zenodo.23865033. No new version DOI is inferred from these numbers.
