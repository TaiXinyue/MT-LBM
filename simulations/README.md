# Simulation experiments

From the repository root, run `Rscript install.R` once. Use the same entry point for Gaussian, Bernoulli and Poisson observations.

```sh
Rscript run.R simulation gaussian size TT 100 --plan
Rscript run.R simulation gaussian size TT 100
Rscript run.R simulation bernoulli signal LBM
Rscript run.R simulation poisson dependence TT
Rscript run.R simulation gaussian estimated-trees TT
```

The arguments are the emission family, study and generating mechanism. The default mechanism is `TT`. For `size`, an optional fourth argument selects one of the six published dimensions. Append `--plan` to print the settings, initialization budget and replication count before fitting. Removing `--plan` runs the selected design.

| Study | Families | Generating mechanisms | Settings |
| --- | --- | --- | --- |
| `size` | All | LBM, TT | Square dimensions 100, 200, 400, 600, 800, 1000 |
| `signal` | All | LBM, TT | Gaussian signal from 0.4 to 0.8 by 0.1. Bernoulli and Poisson signal from 0.3 to 0.8 by 0.1 |
| `dependence` | All | TT | Equal row and column persistence of 1/5, 1/4, 1/3, 1/2, 2/3, 4/5 |
| `tree-error` | Gaussian | TT | True balanced trees, with 0%, 10%, 25% or 50% of row edges, column edges, or both replaced |
| `topology` | Gaussian | TT | Nine ordered pairs of chains, balanced binary trees and spatial minimum spanning trees |
| `estimated-trees` | Gaussian | TT | Distance-guided balanced or minimum-spanning-tree truth. Fit using the true trees or trees estimated from coordinates with noise SD 0, 0.01, 0.03 or 0.05 |
| `aspect` | Gaussian | LBM, CC, TC, TT | Five matrix shapes with 160,000 entries, from 100 × 1600 to 1600 × 100 |
| `roots` | Gaussian | CC, TC, TT | Uniform and three nonuniform generating root distributions, with uniform roots for DW-VEM fits |

LBM generates independent row and column labels. CC uses two chains, TC uses a row tree and a column chain, and TT uses row and column trees. The reference setting is 400 × 400, signal 0.5, persistence 0.6 and both dependency weights equal to one. The generating block matrices are defined once by emission family in `R/data_generation.R`.

The three estimators use `dwLBM` 0.1.1. Each design uses 100 replications with master seed 20261013 and at most 500 outer iterations per fit. For each replication, LBM-MF, DW-MF-VEM and DW-S-VEM share the same three k-means starts and each retains its best final variational criterion. The aspect and root experiments use one k-means start per estimator. The exported method IDs are `LBM-MF_KM`, `TT-MF_KM` and `TT-SVEM_KM`. The column-transition RMSE is named `RMSE_C` in the CSVs and corresponds to the paper's RMSE for B.

Results are written to `results/simulations/`. Each experiment directory contains the design, per-replication metrics, restart records and summary means with Monte Carlo standard errors and valid replication counts. The estimated-tree experiment also exports tree overlap and within-replication accuracy changes relative to the corresponding true-tree fit. Compatible checkpoints resume on a repeated invocation.

Checkpoints record the code, package version and fit settings. To continue an interrupted run from an earlier source version, run that version in its original output directory. To run the current version alongside it, use a separate checkout or move the earlier experiment directory out of `results/simulations/`. The shared `data/` cache can stay in place.
