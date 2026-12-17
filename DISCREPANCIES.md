# Discrepancy register

| Issue | Evidence | Treatment in this project |
|---|---|---|
| Version mismatch | Zenodo: 29 June, published: 6 July, arXiv v2: 8 July 2026. v2 TeX has no supplement. | Cite all versions. Read v1 supplement with date clearly marked. Use current main paper and official executable archive for numerical targets. |
| Odd-K nuisance fitting | v2 section 2.2 defines the central auxiliary sample as a union, while archive `reverse_cross_fitting.py` fits each side separately and averages residuals. | Archive default, plus explicit `odd="pooled"` option. |
| SVAR state dimension and policy position | `data_generator(n=100)` sets n=51, remaps (99,50) to zero-based (50,1). Paper describes policy in the middle. | Preserve executable archive: policy 2 of 51, outcome 51, 100 augmented controls. Do not silently substitute a middle policy. |
| Simulation final HAC bandwidth | Paper section 4: m=1. Archive `stage_two_estimation.py` 'small' branch calls `hac_lrv` without bandwidth, which uses floor(n^.25). | Both returned: archive-compatible tables and m=1 extension at K=6. |
| Different NLO inference | Archive `stage_two_estimation_nlo.py` averages fold HAC variances, while RCF uses stacked-score HAC. | Reproduce original formulas, then compare with common stacked HAC. |
| NLO tuning is RCF-based | `simulations/montecarlo/monte_carlo.py` always invokes the RCF `Calibrator`. | Preserve for the archived NLO comparison and disclose for extension interpretation. |
| Intercepts | Paper score is through origin, but official estimator defaults to `include_constant=True` even when simulation data prep has no constant. | Keep no-intercept score function, but use archive defaults for numerical reproduction. |
| Missing calendar quarters | Official data generator removes 2020Q1–2021Q4 and downstream transformation/LP code operates by position. | Archive-compatible diagnostic plus explicit calendar-aware alternative. |
| LP outcome overlap | Adjacent training origins at horizon h can contain outcomes also present in held-out windows. | Preserve original only for labelled audit. Strict alternative excludes overlapping [t,t+8] windows from fitting and tuning. |
| Upstream data are retrospective | Official input uses interpolation and full-sample seasonal adjustment. | Start from supplied official dataset. Do not claim vintage-safe preprocessing or real-time tradability. |
| R Lasso vs Python Lasso | Same objective/grid and no predictor scaling, but different algorithms/stopping conditions. GDP selected penalties agree with secondary checks, but nuisance residuals differ. | Tight glmnet solutions. Disclose empirical coefficient/CI differences. Saved-residual replay isolates second stage to machine precision. |
| MC random stream | Authors use NumPy SeedSequence per configuration, while R uses documented common random numbers. | Exact coefficient fixture, same innovation distribution, different finite MC draws. Report MCSEs. |
| Reduced Monte Carlo count | Main paper uses 10,000, and expanded-grid pilot projects roughly 1.6–2.3 hours on six workers. | Complete 1,000 per cell, preserve runtime evidence and full 10,000 rerun command. |
| Structural vs projection target | Misspecified controls can include policy descendants. | Bias/coverage evaluated at paper target .5. Also compute the conditional projection target from P. |
| Conditional inference assumptions | Disjoint sample indices do not establish stochastic independence, conditional stability, or joint reversibility. | Test engineering properties only. Do not present those tests as proof of inferential assumptions. |

Full empirical differences, including GDP at every horizon, are in `results/replication_check.csv`. Calendar-aware estimates combine two modifications and are not an exact-paper replication. The second-stage residual replay uses author-generated residuals and is reported separately from the fresh R estimates.
