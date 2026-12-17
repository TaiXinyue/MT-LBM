# Cora document–term biclustering

The Cora analysis uses a binary matrix of 2,708 papers by 1,432 terms, with seven document classes and six term classes. Document labels are used for evaluation. Both emission families use LBM-MF, DW-MF-VEM and DW-S-VEM from `dwLBM` 0.1.1. The Bernoulli analysis also uses the bundled `hlbmBern` 0.1.0.

## Data and dependencies

From the repository root, run `Rscript install.R cora`. The native packages require a C/C++ compiler.

For a fresh data preparation, save the [pinned Cora MAT file](https://raw.githubusercontent.com/karenlatong/AGC-master/7425be3b6b9cc2b0adaf65b184f3cbb9beb1af7b/cora.mat) as `cora/raw/cora.mat`, then run:

```sh
python -m pip install -r cora/scripts/requirements-rebuild.txt
Rscript run.R cora prepare
```

Preparation checks the raw SHA-256, builds the matrix and rooted trees, and verifies the directed edges against those used in the paper. Sparse SVD values may differ across numerical libraries. To import the original prepared inputs instead, run `Rscript run.R cora prepare --frozen prepared/Cora/df_1_archive`. This checks all 18 file hashes before copying.

## Run the analysis

| Command | Result |
|---|---|
| `Rscript run.R cora plan` | Display the seven full-data method/family settings and their selected weights. |
| `Rscript run.R cora fit` | Run five repetitions of five complete starts per setting and collect the results in `cora/results_Cora_compare5x5/`. |
| `Rscript run.R cora fit bernoulli` or `Rscript run.R cora fit poisson` | Run one family. After both finish, run `Rscript run.R cora collect` to generate the combined tables and figures. |
| `Rscript run.R cora select` | Write the sum-score grid and selected dependency weights to `cora/results_Cora_SHARP_sum5x5/`. |
| `Rscript run.R cora plot` | Select the weights and render the four SHARP heatmaps and their combined panel in `cora/figures_SHARP_sum/`. |
| `Rscript run.R cora plan grid` | Display the weight-search budget. |
| `Rscript run.R cora grid bernoulli` or `Rscript run.R cora grid poisson` | Recompute the grid for one family. Use `grid both` to run both sequentially. |

The selector and full-data fits use the 100 published unrounded grid scores in `supplement/cora_sharp_sum_scores.csv` until a new grid run starts. Once started, the new grid must be complete for both families before selection. All four DW method/family pairs select $(3,1)$ from the archived scores.

Each grid uses 30 common masks, approximately 20% held-out entries, and five starts per mask for each of the 25 pairs in `c(1,3,5,7,9)^2`. Masked fits use the observed-entry kernel in `../shared/masked_engine.cpp`. Selection maximizes the sum of the row and column SHARP scores among candidates with 150 successful starts, 30 converged retained fits, and two finite scores. Ties favor smaller row weight followed by smaller column weight.

For full-data comparisons, the final method-specific objective selects one start within each repetition. Each start uses graph-smoothed spherical k-means for rows and spherical k-means for columns, with 5% uniform softening. The seed is 20261110, the iteration limit 1,000, the minimum 10, patience 5 and tolerance 1e-8. Bernoulli HLBM uses row and column regularization weights 3 and 0 and old-membership damping 0.7.

## Attribution

The workflow is distributed under GPL-3. The Bernoulli HLBM adapts the external-field model of Riverain, Fossier and Nadif (2022) and the [dcblockmodels implementation](https://github.com/ThalesGroup/dcblockmodels/tree/0823c4db5f32343dbb665eca5d56f193a4d0a5a8). Its source archive includes the implementation provenance and upstream MIT license. [License notice](docs/LICENSE-dcblockmodels)
