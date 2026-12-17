# Indian Pines experiment settings

## Fitting data and structures

The corrected AVIRIS cube provides 21,025 pixels and 200 retained bands. Pixels are ordered first by image row and then by image column. One global mean (2652.389109869172) and one sample SD (1592.3403097185064) transform all 4,205,000 entries. Each of the three likelihood-based methods estimates the Gaussian block means with residual SD fixed at one. The analysis fixes 16 pixel groups and six band groups. [Data sources and preparation](../README.md#data).

The pixel tree is a minimum spanning tree on the four-neighbor image grid. All candidate edges have unit length. Kruskal's algorithm resolves these ties using an edge permutation generated with seed `20261105`. The tree has 21,024 edges and is rooted at the first pixel in lexicographic order. Consecutive retained bands form a chain rooted at band 1. These structures and the full-scene standardization are shared across fits and stability perturbations.

## Initialization and optimization

All methods use GSC–GSC initialization. For the signed, standardized matrix, a rectangular SVD gives the leading 16 left and six right singular vectors. Each embedding is normalized row by row. One Lloyd k-means run per axis gives the initial labels for each start. For an axis with `G` groups, the assigned group receives initial probability `0.95 + 0.05/G` and each other group receives `0.05/G`. Corresponding starts are shared across methods and weight pairs. The main seed is `20261110`.

Each iteration runs an M-step followed by the row and column E-steps. The iteration limit is 1,000. Convergence requires five consecutive eligible relative objective changes below `1e-8`, starting no earlier than iteration 10. A terminal M-step supplies the final objective. Among successful starts with a finite objective, the largest value wins. Exact ties retain the earliest start.

## Full-data comparison

The `fit` command uses the GSC–GSC weights reported in the paper.

| Method | Row weight | Column weight | Repetitions | Starts per repetition |
|---|---:|---:|---:|---:|
| LBM-MF | – | – | 5 | 5 |
| DW-MF-VEM | 1 | 5 | 5 | 5 |
| DW-S-VEM | 5 | 1 | 5 | 5 |

Full-data fits call `dwLBM::fit_dw_lbm`. The table reports the mean and sample SD over the five retained fits for each method. Pixel labels are assigned by maximizing the fitted marginal memberships. ACC uses optimal matching of predicted and reference classes, NMI uses the arithmetic mean of the two partition entropies, and ARI is the adjusted Rand index. Evaluation uses all 10,249 annotated pixels. The other 10,776 pixels also contribute to fitting. Reference band labels are unavailable.

## SHARP grid and heatmaps

The separate `grid` command evaluates all 25 pairs in `{1,3,5,7,9} × {1,3,5,7,9}` for each DW estimator. Each candidate uses the same 30 masks. A mask omits 40 of 200 entries in every pixel row, a total of 841,000 entries, while retaining every pixel and band. The masked GSC initialization fills excluded entries with the observed column mean. The Gaussian likelihood and sufficient statistics use only the 3,364,000 observed entries. [Observed-entry implementation](../../shared/masked_engine.cpp).

Each masked fit uses five starts. The entire grid comprises 3,750 fits per method. For each axis, marginal modes from the retained fits define a co-membership fraction for every pair of nodes. Average-linkage clustering of one minus this fraction gives the consensus partition, using `fastcluster` by default. The SHARP statistic compares within-group and between-group co-membership proportions. Row scoring uses 221,014,800 pixel pairs. A packed double distance vector occupies about 1.65 GiB before linkage workspace is allocated.

A candidate is eligible when all 150 starts succeeded with finite objectives, all 30 retained fits converged and supplied complete partitions, and both axis scores are finite. The largest unnormalized sum of row and column scores determines each method's weights. Exact ties favor smaller row weight and then smaller column weight. The heatmaps mark the winner saved by each grid run. Each panel has its own color scale.
