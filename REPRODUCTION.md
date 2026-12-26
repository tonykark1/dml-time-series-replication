# Reproducing the two time-series DML studies

The Italian study checks a published estimator. The [Greek application](https://github.com/tonykark1/greece-bank-capital-dml/tree/a7d314577f3dbdcfaf21e9f229ae1570d0814517) asks whether similar methods support a credible interpretation with only 40 observations. Each study has its own data, R environment and working directory. Running one never requires installing the other.

## Verify the published numbers offline

From this repository root, put the Greek checkout beside it. These first two commands require network access only to obtain a fresh copy. Skip them if you already have this revision.

```sh
git clone https://github.com/tonykark1/greece-bank-capital-dml.git ../greece-bank-capital-dml
git -C ../greece-bank-capital-dml checkout --detach a7d314577f3dbdcfaf21e9f229ae1570d0814517
```

With both checkouts available, run the read-only, base R check. It accepts a different path to the Greek repository as its only argument.

```sh
Rscript --vanilla scripts/check_studies.R ../greece-bank-capital-dml
```

* **Italy.** The [saved error columns](results/archive_residual_replay.csv) record full-precision discrepancies below 1e-14 across 45 coefficients and their interval bounds. The separately rounded CSV coefficient pairs differ by up to 1.07e-14 when read back. The script checks those pairs against 2e-14 and the stored errors against 1e-14. The maximum fresh glmnet gap is about 0.01843 in scaled units. The [simulation audit](scripts/verify_snapshot.R) rebuilds summaries from saved draws. In 80 of 90 bias comparisons the gap falls within 1.96 times the R run's Monte Carlo standard error. This descriptive comparison omits uncertainty in the reference run.
* **Greece.** The script checks the hashes of all three baseline tables, checks the −0.35% pre-treatment GDP placebo and retains the infeasible fourth horizon. It reconstructs nominal 95% interval coverage from estimates and standard errors for the true coefficient 0.5. At sample sizes 40 and 200, respectively, 415 and 429 of 500 intervals include the truth.

These checks use saved results. They do not fit new nuisance models or generate new draws.

## Re-estimate from the inputs

Use separate clean working copies because each pipeline writes results. Use R 4.6.1 and run each block from the indicated repository root. Restoring each local library requires access to the package sources.

### Italy

```sh
Rscript --vanilla scripts/bootstrap.R
Rscript --vanilla -e 'Sys.setenv(DML_FORCE_MC="true", DML_MC_REPS="1000", DML_WORKERS="6"); source("scripts/run_all.R")'
```

The [source fetcher](scripts/fetch_official.R) verifies the Zenodo ZIP on first extraction. The force flag bypasses cached cells. Compare [archive and strict calendar results](DISCREPANCIES.md) separately. The archive uses row positions across missing quarters. The strict sensitivity purges overlapping outcome windows. Each outcome now reuses the fitted treatment residuals across its nine horizons, with calibration performed on the final folds.

### Greece

```sh
Rscript --vanilla scripts/bootstrap.R
Rscript --vanilla scripts/run_all.R
Rscript --vanilla scripts/verify_reproducibility.R
Rscript --vanilla scripts/render_report.R
Rscript --vanilla scripts/audit_outputs.R
```

Leave GREECE_MC unset for the 500-draw baseline. Preserve the frozen [input vintage](https://github.com/tonykark1/greece-bank-capital-dml/blob/a7d314577f3dbdcfaf21e9f229ae1570d0814517/data/raw_manifest.csv). The verification script checks all 378 empirical rows, checks baseline hashes and repeats the first and last simulated draws per method and sample size. The Greek design uses training-specific scaling, a relative penalty grid, pooled scores and calendar-aware HAC. Outcome and treatment share predictor scaling within a given training set. Tuning and final fits use separate training sets. The Greek partially linear simulation and Italian SVAR answer different questions, so their coverage rates should never be pooled.
