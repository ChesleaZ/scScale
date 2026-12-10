# scScale

scScale fits two model families for single-cell scaling analysis:

* **Spike model:** MP bulk calibration, BBP spike inversion, fixed-reference component calibration, and RNA-target information prediction. Use `scscale_fit()` for a spectrum, `scscale_spike_calibrate()` for measured component strengths, and `scscale_spike_fit()` for paired count matrices.
* **Empirical model:** fit UMI, cell-number or batch-number information curves independently with `scscale_empirical_fit()`. No joint or sequential empirical calibration is needed.

## Reproduce Supplementary Figure S1

The main example is the exact COMBAT donor H00067 subset: 4,000 cells and 2,000 fixed genes. It does not use T cells or reproduce Figure S2.

```r
library(scScale)
data(combat_s1)
mp <- lapply(combat_s1$spectra, function(eigenvalues)
  scscale_fit(eigenvalues, input = "eigenvalues", n = combat_s1$n,
    p = combat_s1$p, fit_umi = FALSE, mp_max_iter = 300, mp_grid_n = 20000))
q <- scscale_spike_calibrate(combat_s1$calibration)
q[1:6, ]
```

Expected ordinary, centered R² for the first six affine component fits:
**0.986, 0.991, 0.928, 0.977, 0.984, 0.985**.
The plotted quantity is fixed-reference **q**, not the covariance eigenvalue d.
The bundled data contain the complete spectra and replicate component-calibration measurements, not raw expression counts. These inputs reproduce the RMT fitting step offline. The raw-data recipe in `inst/reproduce/combat-s1` records the exact cell selection, normalization, NumPy thinning seeds and fixed feature panel; it requires the source COMBAT h5ad file.

The tutorial also compares empirical and spike-model RNA–ADT curves side by side for cell number and UMI depth on the same donor subset. No joint-fit panel is shown.

[COMBAT tutorial](https://ChesleaZ.github.io/scScale/tutorials/combat-s1.html)

## Fit independent empirical laws

```r
umi_fit <- scscale_empirical_fit(umi_observations, axis = "umi",
  d = 10, n_reference = 10000, level_col = "rho", seed = 20260823,
  control = list(maxit = 10000))
cell_fit <- scscale_empirical_fit(cell_observations, axis = "cell")
batch_fit <- scscale_empirical_fit(batch_observations, axis = "batch",
  n_reference = 10000)
cell_fit$metrics
predict(cell_fit, c(1000, 4000, 16000))
```

Supply `I_empirical` and the selected axis column (`U`, `n`, or `B`). Each call fits one method-target pair at fixed values of the other design variables. `level_col = "rho"` scores UMI R² across planned thinning-rate means; it does not change the optimizer's grouping by measured UMI.

UMI uses the five-parameter effective recoverability law with its existing smooth signal floor. Cell number uses `I(n) = I_infinity - C * log1p(B/n)` with all three parameters free. Batch uses `I(B) = I_B1 - C_B * log1p(A_B*(B-1)/n_reference)` fitted to replicate observations. UMI and cell fits use inverse variance of the level mean when estimable, otherwise equal weights. R² is unweighted and centered, evaluated across level means; replicate R² is reported separately. Constant outcomes return `NA`, and negative R² is retained.

For batch correction, center each native RNA representation **before** subspace extraction and MI scoring:

```r
# Features/components in rows; matched cells in columns.
corrected <- scscale_batch_center(rna_embedding, participant_id)
```

This subtracts each participant's feature means, equivalent to residualizing on a full categorical batch design. It removes between-participant biological means as well as technical offsets. Keep targets, cohorts and scoring ranks fixed when comparing before and after correction. Pass the resulting MI observations to the batch fitter; fitting a curve cannot itself correct an embedding.

## Diagnostics and migration

Inspect `$diagnostics`, not just R². Cell curves near the inverse-n limit can fit well while C and B remain poorly identified. Batch fits without B=1 may not identify the one-batch intercept. The UMI asymptote can reach its imposed upper bound.

The old `scscale_effective_cell_calibrate()` and `_B()` entry points are deprecated compatibility functions. Replace them with a fresh independent `axis = "cell"` call. `scscale_effective_fit()` remains the legacy UMI engine. Multidimensional *predictions* from the spike model remain supported; they are not joint empirical fits. Older CITE-seq tutorials are historical examples and are not the current manuscript reproduction workflow.
