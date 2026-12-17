# Markov tree latent block models for biclustering

This repository contains the paper's simulations and its Cora and Indian Pines analyses. Full-data fits for LBM-MF, DW-MF-VEM and DW-S-VEM use `dwLBM`. The Bernoulli Cora analysis also includes HLBM.

## Getting started

Use R with a C++14 compiler (Rtools on Windows). From the extracted project folder:

```sh
Rscript install.R
Rscript run.R simulation gaussian size TT --plan
```

The first command installs the simulation dependencies and the bundled `dwLBM` package. The second displays the Gaussian TT matrix-size design. Omit `--plan` to fit it. For a real-data study, use `Rscript install.R cora` or `Rscript install.R indian-pines`. `Rscript install.R all` installs the R dependencies for both. Cora's data preparation also uses Python. The study guides provide the data instructions.

| Study | Examples | Details |
|---|---|---|
| Gaussian, Bernoulli, Poisson simulations | `Rscript run.R simulation gaussian size TT` | [Simulation designs](simulations/README.md) |
| Runtime and fixed-parameter E-step studies | `Rscript run.R timing fixed50 --plan` or `Rscript run.R fixed-e 100 --plan` | [Computational studies](package-studies/README.md) |
| Cora | `Rscript run.R cora plan` | [Document–term analysis](cora/README.md) |
| Indian Pines | `Rscript run.R indian-pines plan` | [Pixel–band analysis](indian-pines/README.md) |

## Implementation

The [dwLBM 0.1.1 source archive](package/dwLBM_0.1.1.tar.gz) contains the complete R and C++ package sources. Its SHA-256 is `0028bb2d2134aa57a076e7a2ea62ae48c1215d77c000be793096139debd0af17`. Standard simulations and timing studies call the installed package. The Gaussian posterior-approximation study holds the true parameters fixed and runs its original standalone C++ E-steps through `Rcpp::sourceCpp`. Real-data SHARP fits use the shared observed-entry C++ code to handle masking.

## Real-data scripts

| Study | Data preparation and tree construction | SHARP weight selection |
|---|---|---|
| Cora | `cora/scripts/prepare_data.py` prepares the document–term data, and `cora/scripts/cora_features.py` builds the document and word trees. | `Rscript run.R cora select` uses the saved scores. `Rscript run.R cora grid both` recomputes them. |
| Indian Pines | `indian-pines/R/data.R` prepares the pixel–band matrix, spatial tree and ordered band chain. | `Rscript run.R indian-pines fit` fits the reported GSC–GSC models using the paper's SHARP weights. `Rscript run.R indian-pines grid` recomputes both 25-pair grids for the heatmaps. |
