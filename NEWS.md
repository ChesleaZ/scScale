# scScale 0.2.1

- Select the best converged UMI start and accept refinement only when it converges. This prevents degenerate boundary refinements from replacing valid solutions. Equations and parameter bounds are unchanged.

# scScale 0.2.0

- Empirical fits now implement manuscript Equations 2--4 directly: cell and batch have three parameters; UMI has four, including D.
- Removed the five-parameter effective UMI model, smooth recovery threshold and ceiling cap. Spike-model calculations are unchanged.
- Breaking API: empirical fits no longer accept d, n_reference or B_bounds. Use A_bounds for the shape search interval. Coefficients use A and C; UMI additionally reports D, and batch A absorbs the former division by n_reference.
- Fits use C >= 0, A > 0 and (for UMI) D >= 0. Predictions require U + D > 0. Search bounds and boundary diagnostics are retained; no ceiling-identification claim follows from a high R-squared.
- Tutorial empirical curves and bundled empirical reference results regenerated using the corrected equations.

# scScale 0.1.1

- Support the batch law through the existing `scscale_empirical_fit(axis = "batch")` API; score inputs must already reflect batch-wise centering.
- Retain independent UMI and cell-number fitting, with no joint or sequential fit.
- Refine degenerate UMI Nelder–Mead solutions with a same-objective BFGS retry.
- Add batch fitting tests and retain the five-function public API and existing tutorial.

# scScale 0.1.0

- Keep the five functions used by the current tutorial as the public API.
- Remove unused joint/sequential interfaces, batch fitting and correction APIs, historical tutorials, old datasets, and their documentation.
- Retain required MP, BBP, preprocessing, optimization and prediction calculations internally.
- Spectral fitting no longer attaches legacy target or UMI analyses. Component calibration is separate.
- This is a breaking API cleanup; use the current tutorial for supported workflows.

# scScale 0.0.6

- Add matched COMBAT empirical-versus-spike plots for separate cell and UMI axes.
- Fix spike predictions to include the fitted affine component intercept.

- Add independent UMI, cell and batch fitting through `scscale_empirical_fit()` with level-mean R² and numerical diagnostics.
- Deprecate sequential cell calibration; retain compatibility for existing scripts.
- Add participant-wise representation centering before subspace scoring.
- Add the exact 4,000-cell COMBAT Figure S1 spectral/calibration inputs and tutorial; no Figure S2 example.
- Default paired spike calibration to affine fits on equally weighted depth means. Use `q_through_origin = TRUE` to request the previous zero-intercept model. R² is now consistently centered.

# scScale 0.0.3

- Added the DOGMA-Seq held-out representation protocol through
  `scscale_representation_heldout_mi_grid()`: one fixed evaluation set,
  nested training prefixes, 50 default replicates, and canonical directions
  learned only on training cells. Added the matching direct
  `B_reference` cell-law calibration with inverse-variance weighting.
- Rebuilt the spike-model tutorial around four MP diagnostics, three UMI
  linearity diagnostics, and the fitted UMI and cell-number scaling curves.
- Rebuilt the effective-model tutorial around direct empirical RNA--ADT MI
  calibration on the full GSE164378 dataset.
- Added a full PCA representation tutorial using externally generated
  `irlba` RNA cell scores, raw ADT counts as the target,
  post-representation cell subsampling, and effective marginal and joint
  scaling predictions.
- Representation MI grids now accept count and normalized matrix targets in
  addition to target representations and vectors.
- Cell-subsampling seeds in representation MI grids are now keyed by view,
  cell count, and replicate, so adding or removing another grid point cannot
  resample the conditions that remain.
- Made the canonical spike UMI calibration implementation match its stated
  model: zero-intercept OLS of spike strength against raw median UMI depth.
- Added a representation-first effective-model workflow:
  `scscale_thin_umi()` creates full-cell UMI views,
  `scscale_representation_grid()` validates externally generated embeddings,
  and `scscale_representation_mi_grid()` samples cell-number replicates after
  representation generation.
- Effective fits now infer calibration metadata from representation MI grids,
  and the standard UMI, cell-number, and joint scaling functions accept
  effective-model fits.
- Ordered the tutorials as spike model fit, direct effective-model fit, PCA
  representation workflow, and spike versus effective-model fit.
- Removed the retired direct empirical cell, UMI, joint, and batch scaling-law
  fits. Empirical MI subsampling remains as calibration input for the
  UMI-anchored effective model.
- The supported model families are now the Gaussian spike model and the
  UMI-anchored effective model. Effective cell-number calibration uses one
  nonnegative parameter: `B_reference` for held-out representation MI, or
  \(\gamma\) for the original same-sample calibration.
- `scscale_effective_fit()` now constrains `I_infinity` to at most twice the
  maximum empirical MI by default. Fits reaching this ceiling retain their
  observed-range curve but set `I_infinity_identified = FALSE`, record the
  upper boundary, and emit an explicit warning. Set
  `I_infinity_max_factor = Inf` to disable this safeguard.
- The UMI-anchored effective model now applies a parameter-free shifted
  softplus to the linear signal, keeping it strictly above `sqrt(d / n)`,
  before evaluating the original RMT recoverability. This removes the
  residual threshold transition while retaining the linear strong-signal
  limit. The UMI-anchored cell-number law holds
  those fitted UMI parameters fixed and estimates only its scale \(\gamma\),
  without applying a BBP indicator or an additional gate to the correction.
  Its fixed reference level is now the empirical MI at \((n_0,U_0)\), rather
  than the possibly biased theoretical UMI-fit value; this anchor is observed
  and therefore does not add a fitted parameter.
- `scscale_empirical_mi()` and `scscale_empirical_inu_grid()` now accept
  separate `x_rank` and `y_rank` values for matrix--matrix MI while retaining
  `r` as the backward-compatible shared-rank default.
- The canonical UMI calibration now constrains every component law to
  `q_X,k(U) = b_k U`. Enforcing `q_X,k(0) = 0` removes the large positive
  intercepts that previously kept recoverability nearly saturated at low
  UMI depth.
- Calibrated spike-model MI now deattenuates the observed reference PC
  alignment before extrapolation. The fitted object stores the observed
  overlap as `alignment$P` and the regularized calibration as `alignment$K`;
  predictions apply state-specific recoverabilities to `K`, avoiding the
  previous double attenuation at the reference dataset.
- Changed the canonical UMI spike calibration to estimate
  \(q_{X,k}(U)=[\widehat v_k(U)-\widehat\tau_X^2(U)]_+/
  \widehat\tau_X^2(U)\) directly along fixed reference directions. The noise
  estimate now comes from the fixed full-depth residual subspace, and the
  package fits \(q_{X,k}(U)=b_kU\) by zero-anchored ordinary least squares.
- Cell-number scaling is now a pure prediction: \(q_{X,k}(U)\) is independent
  of \(n\), cell number enters only through \(c_X(n)=p_X/n\), and the package
  then calculates \(\theta_X(n,U)\) and MI.
- Added `scscale_spike_fit()` as the canonical complete spike-model
  calibration, with stable reference directions, per-spike UMI parameters,
  and one shared state evaluator.
- Added fit-object interfaces for `scscale_cell_scaling()`,
  `scscale_umi_scaling()`, and `scscale_joint_scaling()`.
- Added `scscale()` as the single user-facing entry point for the complete
  paired UMI-by-cell-number scaling workflow.
- Added `plot.scscale_model()` for UMI, cell-number, and joint-grid scaling
  plots.
- UMI plots now use a dense curve reconstructed from the fitted per-spike
  linear UMI parameters instead of connecting raw depth refits.

# scScale 0.0.2

- `scscale_umi_mi()` now saves a long per-reference-spike `scaling` table.
- Added per-spike linear UMI parameters in `q_fit_rate`: intercept, slope,
  fitted R-squared, number of sampled rates, and number of detected rates.
- Added `q_X_rate_hat` to the long table and total-spike summaries in `q_total`
  and `q_total_rate_fit`.
