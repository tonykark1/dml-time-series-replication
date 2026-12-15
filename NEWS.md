# News

## v0.1.0 (2026-12-15)

First tagged release of the R replication and audit of Ciganovic, D'Amario and Tancioni (2026).

- The simulation comparison is rebuilt from the 1,000-draw run. Bias lies within Monte Carlo error in 80 of 90 cells and coverage in 85 of 90. `scripts/verify_snapshot.R` checks this in CI.
- `DML_FORCE_MC` forces a fresh Monte Carlo run without deleting checkpoints.
- The uniform-fixture exporter writes to `data/raw`.
- The simulation figure legend no longer overlaps the axis labels, and the report has no hard-coded date.
- The README has a quick start on one simulated draw and a validation findings table, and CI reports test coverage.
- The README opens with a model card, and the Italian GDP first stage is cross-checked against scikit-learn (`scripts/crosscheck/`).
