# Runtime and fixed-parameter studies

Run these commands from the repository root. Use the bundled dwLBM 0.1.1 for the runtime comparison. The fixed-parameter study requires Rcpp, RcppArmadillo and an R-compatible C++ compiler. Add `--plan` to a fitting command to display its design.

## Runtime

```sh
Rscript run.R timing selected
Rscript run.R timing fixed50
Rscript run.R timing plot
```

| Command | Protocol and reported time |
| --- | --- |
| `timing selected` | Fits LBM-MF, DW-MF-VEM and DW-S-VEM. Within each KM or random initialization strategy, the largest final objective selects one of 30 starts. The reported time includes the initialization and fitting of that selected start. |
| `timing fixed50` | Starts all three methods from one common KM initialization. Each fit runs 50 outer iterations and a terminal M-step. The reported fitting time begins after initialization. |
| `timing plot` | Reads both sets of timing summaries and makes the retained-method plots. The selected-start plot distinguishes KM and random initialization. The fixed-iteration plot uses the number of matrix entries on the horizontal axis. |

Both protocols generate Gaussian TT observations with `K=L=3`, `p=0.6`, `r=0.5`, unit variance and `kappa_X=kappa_Z=1`. The archived size grid is 50, 100, 200, 400, 600, 800 and 1000, with 100 replications at each size. Compilation and warm-up take place outside the fitting timers.

## Fixed-parameter posterior comparison

```sh
Rscript run.R fixed-e 100
Rscript run.R fixed-e 200
Rscript run.R fixed-e 400
Rscript run.R fixed-e collect
Rscript run.R fixed-e plot
```

`fixed-e all` runs the three sizes in sequence. All simulations use the shared Gaussian generator. The fixed-parameter design has its own keyed seeds and draws the uniform root states without sampling weights, as in the original experiment. Three shared KM starts are aligned at the true parameters. DW-MF-VEM and DW-S-VEM iterate only their E-steps using the standalone [C++ kernel](src/fixed_e.cpp). All parameters stay fixed, and both methods retain the start with the largest ELBO.

The original design uses 100 replications of all nine combinations of `p = (1/3, 0.6, 0.85)` and `r = (0.2, 0.5, 1)`. The paper plots the slice at `p=0.6` against signal strength and the slice at `r=0.5` against dependence. The KL panels use the paired difference in ELBO per latent label. The CARI panels use marginal-mode assignments. `fixed-e check` validates the KL identity against exact enumeration on a tiny case and checks inference at all three matrix sizes.

Outputs default to `results/package-studies/`. Fitting checkpoints record the study settings and source hashes. Use the same output directory to resume an interrupted run with the same settings and source. After changing the study or simulator code, start in a fresh directory, for example with `Rscript run.R fixed-e 100 --output=results/revised-studies`, and pass that same `--output` to subsequent fitting, collection and plotting commands. Timing studies accept the same option. `--replications=N` selects a smaller run for checking code. The fixed-E plotting scripts expect the complete paper design.
