# Indian Pines

The Indian Pines analysis fits LBM-MF, DW-MF-VEM and DW-S-VEM to the full standardized pixel–band matrix. All three methods use the GSC–GSC initialization in the paper's comparison table. The reported SHARP weights are `(1, 5)` for DW-MF-VEM and `(5, 1)` for DW-S-VEM, in row–column order.

## Reproduce the full-data comparison

Run these commands from the repository root.

```sh
Rscript install.R indian-pines
Rscript run.R indian-pines prepare
Rscript run.R indian-pines plan fit
Rscript run.R indian-pines fit
Rscript run.R indian-pines collect
```

`fit` uses the reported weights directly. It runs five optimization repetitions with five starts per repetition for each estimator, for 75 full-data fits. To fit one method, append its name, for example `Rscript run.R indian-pines fit DW-S-VEM`.

Per-method DW results are in `indian-pines/results_IndianPines_SHARP_L6/{MF,S}/GSC/`. The independent fits and the combined table are in `indian-pines/results_IP_L6_LBM_MF/`. In `comparison_mean_SD.csv`, compare the means and sample SDs of `ACC`, `NMI_arithmetic` and `ARI_row` with the paper. The measures use the 10,249 annotated pixels. All 21,025 pixels enter the fits.

## Recompute SHARP and draw the heatmaps

The following command checks the score at the published DW-S-VEM weight pair.

```sh
Rscript run.R indian-pines grid DW-S-VEM 5 1
```

This command fits 30 masks with five starts each. It writes the row score, column score and their sum to `indian-pines/results_IndianPines_SHARP_L6/S/GSC/cells/g11/SHARP_cell.csv`. The two numbers on the command line are the row and column weights, respectively.

The full grid compares all weight pairs and supplies the two heatmaps.

```sh
Rscript run.R indian-pines plan grid
Rscript run.R indian-pines grid
Rscript run.R indian-pines plot
```

`grid` evaluates 25 weight pairs for each DW method, with 30 shared masks and five starts per mask. To run one grid at a time, append `DW-MF-VEM` or `DW-S-VEM` to the command. Each method writes `SHARP_all_configurations.csv` and `selected_kappa.csv` in its own results folder. Compare that selection with the weights above. The `plot` command reads both completed grids and writes the two panels and their combined figure under `indian-pines/results_IndianPines_SHARP_L6/figures_sharp_GSC/`. [Experiment settings and scoring](docs/EXPERIMENT.md).

## Data

The inputs are the corrected 145 × 145 × 200 AVIRIS scene and its 145 × 145 reference image. `prepare` retrieves missing MAT files from the source or its pinned mirror and checks each file against the recorded SHA-256 digest. For offline use, copy both files to `indian-pines/data/raw/` before running `prepare`. [Filenames, URLs and checksums](data/raw/provenance.csv).

Preparation orders pixels by image row and then image column, standardizes the data using one global mean and sample SD, and saves the matrix, index maps, spatial tree, band chain and checksums under `indian-pines/prepared/IndianPines/`.

Baumgardner, Biehl and Landgrebe (2015) describe the source scene in *220 Band AVIRIS Hyperspectral Image Data Set: June 12, 1992 Indian Pine Test Site 3*. [Purdue University Research Repository](https://doi.org/10.4231/R7RX991C) · [Scene catalogue](https://www.ehu.eus/ccwintco/index.php/Hyperspectral_Remote_Sensing_Scenes).
