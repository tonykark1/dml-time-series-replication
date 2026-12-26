# Double Machine Learning for Time Series - R replication and audit

[![tests](https://github.com/tonykark1/dml-time-series-replication/actions/workflows/tests.yml/badge.svg)](https://github.com/tonykark1/dml-time-series-replication/actions/workflows/tests.yml) [![verify](https://github.com/tonykark1/dml-time-series-replication/actions/workflows/verify.yml/badge.svg)](https://github.com/tonykark1/dml-time-series-replication/actions/workflows/verify.yml) [![coverage](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/tonykark1/dml-time-series-replication/badges/coverage.json)](https://github.com/tonykark1/dml-time-series-replication/actions/workflows/tests.yml)

**Can the published estimates be reproduced, and what happens when the method is applied to a much shorter sample?** [Reproduce both studies](REPRODUCTION.md) · [Check the saved results](scripts/check_studies.R)

| Study | Finding | Evidence |
| --- | --- | --- |
| Italian replication and SVAR simulations | All 45 second-stage estimates match at numerical precision using archived residuals. The maximum scaled gap after fresh first-stage fits is about 0.01843. | [Residual replay](results/archive_residual_replay.csv) · [Discrepancies](DISCREPANCIES.md) |
| [Greek bank capital application](https://github.com/tonykark1/greece-bank-capital-dml/tree/a7d314577f3dbdcfaf21e9f229ae1570d0814517) | A pre-treatment placebo of −0.35% and 83% coverage of nominal 95% intervals in the 40-observation simulation undermine causal interpretation. | [Estimates](https://github.com/tonykark1/greece-bank-capital-dml/blob/a7d314577f3dbdcfaf21e9f229ae1570d0814517/results/estimates.csv) · [Simulation](https://github.com/tonykark1/greece-bank-capital-dml/blob/a7d314577f3dbdcfaf21e9f229ae1570d0814517/results/simulation_summary.csv) |

## Model card

| | |
|---|---|
| Purpose | An independent R replication of the time-series double machine learning estimator (reverse cross-fitting, Goldilocks tuning, HAC inference): its SVAR simulations and its Italian macroprudential application. |
| Intended use | Checking and reusing the estimator in R, with every gap between paper, archive code and replication logged. |
| Not for | Causal policy conclusions about Italian bank capital. The calendar-aware sensitivity changes the estimates materially. |
| Data | The authors' Zenodo replication package (Italian quarterly macro-financial panel) and simulated SVAR draws. |
| Key assumptions | Lasso nuisances on the archive's penalty grid, archive row-position handling of the missing 2020-21 quarters as the replication target, and 1,000 Monte Carlo draws per cell. |
| Known weaknesses | 10 of 90 simulation bias cells fall outside Monte Carlo error. glmnet and scikit-learn stop differently. Paper and code disagree in places (findings F2-F7). |
| Headline metrics | Second stage matches all 45 published Italian coefficients to 1e-14 on the authors' residuals. Maximum scaled coefficient gap after fresh glmnet fits is about 0.01843. Simulation bias within Monte Carlo error in 80 of 90 cells. |
| Cross-check | scikit-learn with the archive's settings reproduces all nine published GDP coefficients to 1.7e-13. See [Independent cross-check](#independent-cross-check). |

## Main result

Fed the authors' saved nuisance residuals, the R second stage (score, fold averaging and HAC variance) reproduces all 45 published Italian impulse-response coefficients and their 95% bounds to within 1e-14 in the saved error columns ([CSV rounding details](REPRODUCTION.md)). Re-estimating the first stage with glmnet instead of scikit-learn gives archive-compatible coefficients that differ from the published ones by approximately 0.01843 at the maximum and by 0.002 at the median, in the paper's scaled units. For GDP the horizon-2 trough is -0.145 against the archive's -0.144. The remaining differences come from the two Lasso solvers' stopping rules. They are logged, together with the places where the paper and the official code disagree, in the 15-entry discrepancy register.

In the SVAR simulations, run with 1,000 draws per T/K cell against the paper's 10,000, absolute bias lies within its own 95% Monte Carlo error of the archive value in 80 of the 90 method/T/K cells and coverage does so in 85 of 90. Eight of the ten bias misses are at T=50 with K between 8 and 10, where the R estimates are roughly 3 to 4.5 percentage points more biased than the archive. The tolerance ignores Monte Carlo error in the reference values, so this comparison is descriptive rather than a formal test. The comparison file is checked against the saved draws by [`scripts/verify_snapshot.R`](scripts/verify_snapshot.R), which also runs in CI. The table shows the K=6 cells (the archive reports only RCF/RMSE at T=1000).

| T | Method | Abs. bias % (R) | Abs. bias % (archive) | Coverage % (R) | Coverage % (archive) |
|---:|---|---:|---:|---:|---:|
| 50 | RCF / Goldilocks | 7.4 | 6.1 | 88.5 | 87.8 |
| 50 | RCF / RMSE | 8.8 | 7.8 | 88.2 | 87.3 |
| 50 | NLO / RMSE | 8.4 | 7.9 | 80.8 | 79.9 |
| 100 | RCF / Goldilocks | 2.7 | 4.0 | 90.2 | 90.3 |
| 100 | RCF / RMSE | 3.9 | 5.2 | 89.2 | 90.0 |
| 100 | NLO / RMSE | 4.1 | 5.4 | 87.9 | 87.7 |
| 200 | RCF / Goldilocks | 1.7 | 2.2 | 93.8 | 92.8 |
| 200 | RCF / RMSE | 2.0 | 2.6 | 93.5 | 92.5 |
| 200 | NLO / RMSE | 1.9 | 2.7 | 92.9 | 91.5 |
| 1000 | RCF / RMSE | 1.3 | 1.7 | 94.4 | 94.1 |

The archive handles the missing 2020-21 quarters by row position. A calendar-aware, purged alternative is run alongside the archive-compatible estimates and changes the Italian estimates materially. It is a sensitivity analysis, not a replication target.

![Simulation comparison with the official 10,000-draw summaries](figures/simulation_comparison.png)

## Quick start

The estimator runs on one simulated draw from the archive's SVAR design in about a second, with only `glmnet` installed. From the repository root:

```r
for (f in c("folds", "nuisance", "score", "dgp")) source(file.path("R", paste0(f, ".R")))

dat <- simulate_svar(T = 200, seed = 1)      # archive SVAR design, true effect 0.5
fit <- fit_dml(dat$X, dat$y, dat$d, K = 6)   # reverse cross-fitting, Goldilocks tuning
z <- fit$result
ci <- z$theta + c(-1, 1) * qnorm(0.975) * z$se
cat(sprintf("theta = %.3f, SE = %.3f, 95%% CI [%.3f, %.3f], n = %d\n",
            z$theta, z$se, ci[1], ci[2], z$n))
```

```text
theta = 0.612, SE = 0.084, 95% CI [0.448, 0.777], n = 198
```

One draw says little on its own. The simulation tables above average 1,000 such draws per cell.

## Validation findings

Scope: an independent R replication of a published estimator and its Italian application, for research use. Discrepancies are detailed in [DISCREPANCIES.md](DISCREPANCIES.md).

| ID | Area | Finding | Severity | Status | Evidence |
|---|---|---|---|---|---|
| F1 | Simulation reporting | The published comparison tables were built from a 10-replication pilot and counted each cell up to three times. | High | Fixed. Rebuilt from the 1,000-draw run and checked in CI. | [`scripts/verify_snapshot.R`](scripts/verify_snapshot.R), `results/replication_check.csv` |
| F2 | Data timing | The archive drops 2020Q1-2021Q4 and then lags and leads by row position, which pairs non-adjacent quarters. | High | Mitigated. A calendar-aware, purged alternative is reported as a sensitivity analysis. | Test "Quarterly leads and lags are calendar-valid in strict sample" |
| F3 | Local projections | Outcome windows of adjacent training origins can overlap held-out windows. | Medium | Mitigated. The strict variant excludes overlapping windows from fitting and tuning. | Test "Strict LP has no overlap of main and auxiliary outcome windows" |
| F4 | Paper vs code | For odd K, the paper pools the auxiliary sample, while the archive fits each side separately. | Medium | Mitigated. The archive default is used, with an `odd = "pooled"` option. | [DISCREPANCIES.md](DISCREPANCIES.md) |
| F5 | Paper vs code | The paper states HAC bandwidth m = 1 for the simulations, while the archive code uses floor(n^0.25). | Medium | Mitigated. Both are reported. | [DISCREPANCIES.md](DISCREPANCIES.md) |
| F6 | Simulation agreement | 10 of 90 bias cells fall outside Monte Carlo error, mostly at T = 50 with K from 8 to 10. The run uses 1,000 draws against the paper's 10,000. | Medium | Open, accepted. Reported per cell. | [Main result](#main-result) |
| F7 | First stage | glmnet and scikit-learn Lasso stop differently, so fresh coefficients differ by up to approximately 0.01843. | Low | Open, accepted. On the authors' residuals the second stage matches to within 1e-14. | `results/archive_residual_replay.csv` |
| F8 | Documentation | The README described a forced Monte Carlo rerun switch that did not exist. | Low | Fixed. `DML_FORCE_MC` is implemented. | [`R/monte_carlo.R`](R/monte_carlo.R) |
| F9 | First stage | F7 attributed the fresh-coefficient gap to the solvers' stopping rules. The GDP first stage was rerun with scikit-learn on the same folds and penalty grid to test this. | Info | Verified. With the archive's settings (default tol, max_iter = 100000) scikit-learn reproduces all nine published GDP coefficients to 1.7e-13. With a tight tolerance it lands within 0.0035 of glmnet instead. | `results/crosscheck_sklearn_gdp.csv` |

## Independent cross-check

The Italian GDP first stage was rerun in Python with scikit-learn's `Lasso`, the solver of the original archive, using this repo's archive-mode folds, penalty grid and Goldilocks rule. Only the nuisance solver changes:

```sh
Rscript --vanilla scripts/crosscheck/export_gdp.R
python scripts/crosscheck/gdp_sklearn.py      # needs numpy, pandas and scikit-learn; about 30 seconds
```

Raw (unnormalized) GDP impulse-response coefficients at horizons 0-8:

| First-stage solver | Largest difference from the published coefficients |
|---|---:|
| scikit-learn, archive settings (default `tol`, `max_iter = 100000`) | 1.7e-13 |
| scikit-learn, tight tolerance (`tol = 1e-10`) | 0.164 (horizon 8) |
| glmnet, tight tolerance (this repo) | 0.161 (horizon 8) |

At horizon 2 the published value is -2.2898 against -2.3049 for both tight solvers. The two tightly converged solvers agree with each other to within 0.0035. The archive's loose default tolerance reproduces the published numbers exactly. This confirms that the gap in F7 comes from where the solver stops, not from the estimator. Run with scikit-learn 1.10.0.

## Citation and pinned sources

Ciganovic, Milos, Federico D'Amario, and Massimiliano Tancioni (2026). “Double machine learning for time series.” *The Econometrics Journal*, advance article utag019, published 6 July 2026. DOI: [10.1093/ectj/utag019](https://doi.org/10.1093/ectj/utag019).

The methodological reference is [arXiv:2603.10999v2](https://arxiv.org/abs/2603.10999v2), dated 8 July 2026 ([HTML](https://arxiv.org/html/2603.10999v2), [TeX source](https://arxiv.org/src/2603.10999v2)). arXiv sources are linked, not redistributed. The publisher's [article page](https://academic.oup.com/ectj/advance-article/doi/10.1093/ectj/utag019/8725747) confirms the citation, but full text/supplement access was restricted. The available [v1 TeX source](https://arxiv.org/src/2603.10999v1), dated 11 March 2026, includes `supplementary.tex`. Its SVAR equations were checked. This older supplement is explicitly versioned and is not represented as the final journal supplement. The v2 source omits that supplementary file.

The primary executable/data reference is the authors' [Zenodo replication archive](https://zenodo.org/records/21030557), DOI [10.5281/zenodo.21030557](https://doi.org/10.5281/zenodo.21030557), deposited 29 June 2026. Filename: `3-replication-package.zip`. Verified MD5: `998ec4f7e5362229536e8cbd88adb466`. It is published under CC BY 4.0. `scripts/fetch_official.R` downloads it on first run, checks the MD5 and extracts it to `sources/official/`, which is not committed. The empirical input `data/raw/data_macroprudential.csv` is the archive's dataset, redistributed under the same licence.

Secondary reference only: [merwanroudane/tsdml](https://github.com/merwanroudane/tsdml/tree/7995bb05de41233fe4e847d002475df7a69f4ec2), commit 7995bb05de41233fe4e847d002475df7a69f4ec2, 28 July 2026. Its fold/calibration source and empirical validation tests were inspected. The MIT-licensed excerpts are kept under `sources/tsdml_*` for reference. Its dataset SHA-256 equals the Zenodo dataset: `b96cec8af4b0f3e666765ea387b5d843f2f5ee1ef5ae6ec3d2d54372c47d4738`. No Python estimator or Python simulation is called by this R project.

## Run from a clean R session

Use R 4.6.1, the version recorded in `renv.lock`. Set the working directory to this folder, then:

```r
source("scripts/bootstrap.R")       # Restore the pinned project-local library
Sys.setenv(DML_MC_REPS = "1000", DML_WORKERS = "6")
source("scripts/run_all.R")         # Empirical, tests, MC, checks, figures, HTML
```

Equivalent terminal commands from this project directory:

```text
Rscript --vanilla scripts/bootstrap.R
Rscript --vanilla scripts/run_all.R
```

`run_all.R` defaults to 1,000 replications per T/K cell and six workers. On the machine used for the committed run the empirical estimation and tests take under a minute and the Monte Carlo about 14 minutes. To run the full paper count:

```r
Sys.setenv(DML_MC_REPS = "10000", DML_WORKERS = "6")
source("scripts/run_all.R")
```

Monte Carlo cells are checkpointed under `results/mc_cells/`. Re-running an identical configuration reuses its checkpoint. To force a fresh calculation without deleting anything, set `DML_FORCE_MC="true"`. Each cell filename identifies T, K, and the replication count. Checkpoints are not invalidated automatically when code changes, so use `DML_FORCE_MC` after editing the simulation code. The 10-replication pilot and its runtime are retained separately. The first run needs network access to fetch the official archive (about 9 MB) from Zenodo.

## Structure

```text
R/                Explicit folds, tuning, score/HAC, SVAR, data and LP functions
scripts/          Environment setup and end-to-end execution
tests/            Executable base-R tests
data/raw/         Original official empirical CSV and fixed coefficient draws
results/          New estimates, MC draws, checks, diagnostics and checkpoints
figures/          Recreated IRFs, simulation comparisons, extension and fold diagram
sources/          Versioned primary sources and pinned secondary-reference excerpts
renv.lock         R/package versions
report.html       Standalone report with embedded figures
```

## Estimator

The explicit PLR score is `(d - m(X)) * (y - ell(X) - theta * (d - m(X)))`, where `ell(X)=E[y|X]` is the reduced-form outcome nuisance. Final point estimates average equal-sized fold slopes. They do not replace this with one pooled slope. The pure no-intercept score is available, while archive-compatible runs include a fold intercept because the official estimator defaults to one.

RCF splits chronologically into K equal blocks, discards the tail remainder, and fits on the larger auxiliary side. Right-hand training rows are reversed. With odd K, the archive fits each side separately and averages predictions. `odd="pooled"` implements the paper's union wording. A preliminary validation block lies inside the auxiliary sample, adjacent to the main block, and is excluded from the tuning fit. Neither tuning nor fitting uses main-block labels. After selection, the nuisance is refitted on the auxiliary sample.

Goldilocks uses an increasing penalty grid, S=3 adjacent penalties, population variance of their RMSEs, and the sum of min–max-normalized local variance and mean RMSE. It selects the lowest-RMSE penalty in the lowest-scoring window. Outcome and policy are tuned separately by fold. `glmnet` uses its Gaussian Lasso objective with `standardize=FALSE`. No full-sample scaling is performed. Empirical nuisances include an intercept. Simulation nuisances do not. Current `glmnet` control uses a tight convergence threshold of 1e-12 and up to one million passes. This differs from scikit-learn's stopping convention and does not promise identical finite-tolerance coefficients.

The archive-compatible HAC computes a centered, time-ordered stacked score, Bartlett autocovariances with denominator `n-K`, and a global residual-treatment Jacobian. The simulation archive uses `floor(n^(1/4))` in the final RCF variance despite the paper's m=1 statement. Empirical LP and common-HAC extension runs use `m=min(h+1,24)`. The archived NLO comparison instead averages fold-specific HAC variances. Both conventions are explicit in `R/score.R`. A fold-intercept finite-sample convention is preserved for reproduction. It should not be mistaken for an independent proof of inference validity.

## Simulation specification and execution

The full grid is p=100 controls, T={50,100,200,1000}, K=4,...,12. The archive's `n=100` interface actually constructs a 51-variable SVAR and augments it with one lag, leaving 100 controls after removing outcome and treatment. Its remapping places the misspecified policy at position 2, not the middle of the 51-variable ordering. We preserve and flag this. The outcome is position 51. The code also supports the correctly specified ordering (policy position 50) but that is not substituted into the benchmark.

The banded asymmetric Phi matrix uses bandwidth 6, strength .12, decay powers 1 and 1.8, above-diagonal factor .6, heterogeneity Uniform(.8,1.2), threshold 1e-4, and spectral-radius cap .95. P has unit diagonal and lower-triangular entries `.7/(1+distance^2)` times Uniform(.4,1.6), with the target entry fixed to .5. Burn-in is 300. Gaussian shocks are generated in R. A small bundled uniform-draw fixture preserves the authors' PCG64-seeded fixed coefficient matrices (seeds 123 and 124). The fixture was exported once with NumPy 2.3.5. All matrix construction, recursive simulation, estimation, and inference are R. Fixture provenance is saved. NumPy is not a runtime dependency.

The simulation Lasso grid is exactly ten equally spaced penalties from .1 to 1. The full paper's 100-penalty empirical grid is not incorrectly substituted into the simulation. The official runner uses RCF calibration even for NLO. The archive-compatible comparison retains this convention. The 1,000-replication run uses a reproducible R Mersenne-Twister stream, with seed `100000 + 10000*T + replication`, common across K/methods. These are independent Monte Carlo draws, not the authors' exact NumPy shock streams. Seed schedule and MC count are the declared execution deviations. DGP coefficients/distributions and grids are preserved.

The ten-replication pilot took 8.43 seconds on six workers (35 summed cell seconds), implying approximately 1.6–2.3 hours for 10,000 across this expanded grid. The delivered run uses 1,000 per cell as the practical bounded run. The 1,000-replication run took 13.5 minutes of wall time on six workers (3,733 summed cell seconds, `results/simulation_runtime.csv`). All T/K cells are completed. No failed replications are silently omitted. Bias is relative to the .5 structural benchmark as in the paper. The misspecified PLR need not target that structural effect exactly. The deterministic population projection target is also recorded in the report.

## Italian application and temporal audit

The official transformed-data input is used, including its upstream seasonal adjustment and semiannual-to-quarterly interpolation. This project does not re-estimate X-13 adjustment from the upstream releases. Policy: Tier 1 capital to risk-weighted assets, first-differenced. Outcomes: Tier 1 capital, risk-weighted assets, real PNFC lending and GDP (100 times log differences), and PNFC spread (first differences). Six specified banking variables are removed exactly as in the archive. Fast financial controls enter contemporaneously. Every retained series also contributes three lags. The empirical design contains 105 columns including the constant, 54 observations, K=6, horizons 0:8, S=3, and 100 linearly spaced penalties from 1e-6 to .1.

Penalties are calibrated at h=0 and reused across horizons, with outcome nuisance coefficients refitted at every horizon. Cumulative responses regress the sum of horizon residuals on the policy residual. Standard errors therefore include cross-horizon dependence through the cumulative score. Confidence intervals are 95%. The archive uses a t critical value with n-2 degrees of freedom when n<100. Scale all IRFs by `.5/(capital_h0-RWA_h0)`. Spread gets an additional factor 100 to basis points. Scale SEs by the same positive factor. This treats the estimated normalization factor as fixed, matching the archive.

The archive's CSV omits 2020Q1–2021Q4, then differences and constructs lags/leads by row position. `empirical_archive.csv` deliberately diagnoses that convention and is not a calendar-safe result. `empirical_strict.csv` instead reindexes quarterly before transforming, drops windows with unavailable quarters, and excludes auxiliary observations whose full outcome windows overlap a main outcome window. It retains 42 observations. It is a sensitivity analysis changing both calendar handling and purging. It is not an isolated estimate of either change. These RCF estimates are retrospective. The input data include interpolation and full-sample adjustment, so neither branch is a vintage-data trading backtest. The forward-only simulation comparison is the explicitly past-only design.

## Checks and portfolio extension

`results/replication_check.csv` includes all 45 empirical coefficients and both confidence bounds, Table 1 and Table 2 bias/coverage cells, unrounded archive targets, absolute/relative discrepancies, signed differences, and MC standard errors. Relative discrepancy is `abs(R-reference)/abs(reference)`. Zero reference values produce NA. “Within own 95% MC error” is descriptive and excludes uncertainty in the authors' 10,000-draw reference. It is not an exact-replication certificate. Bias-percentage MCSE uses the usual absolute-value delta approximation away from zero.

`archive_residual_replay.csv` isolates the second stage using the authors' saved residuals. It is a validation fixture, never counted as a new nuisance-model replication. `nuisance_discrepancies.csv` records the remaining first-stage residual differences.

The extension compares RCF/Goldilocks, RCF/RMSE, NLO/RMSE, random/Goldilocks, blocked/Goldilocks and forward/Goldilocks at K=6 on the same simulated draws. The common-HAC results use m=1. Random and blocked designs use both calendar sides. Forward uses only preceding blocks and reserves the first two blocks for fitting/tuning. Score retention and auxiliary fit shares are reported separately. NLO retains the archive's RCF tuning convention, while the added methods tune within their own auxiliary sets. This is disclosed as a design/tuning comparison, not a perfectly isolated fold-only experiment. Paired Monte Carlo differences and their standard errors are saved in `extension_paired.csv`. The original misspecified DGP contains downstream controls and is not a trading strategy.

Tests cover fold geometry, explicit truncation, disjoint main/tuning/fitting labels, NLO buffers, forward-only ordering, Goldilocks selection, deterministic seeds, no held-out-label effects on nuisance fits, orthogonal-score derivatives, HAC algebra, residual OLS, Lasso/OLS sanity, strict calendar alignment and horizon-window exclusion. Tests verify implementation properties. They do not establish the paper's conditional-stability or reversibility assumptions empirically.

## Licence and attribution

Code in this repository is released under the [MIT licence](LICENSE). The replication archive and empirical dataset are © Ciganovic, D'Amario and Tancioni, CC BY 4.0, and must be cited as in `CITATION.bib`. The `sources/tsdml_*` excerpts are from merwanroudane/tsdml (MIT licence).
