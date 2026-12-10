library(scScale)

set.seed(101)
cells <- paste0("cell_", seq_len(60))
features <- paste0("gene_", seq_len(18))
counts <- matrix(
  rpois(length(features) * length(cells), lambda = 2),
  nrow = length(features),
  dimnames = list(features, cells)
)

views <- scscale_thin_umi(
  counts,
  sampling_rates = c(0.25, 0.5, 0.75, 1),
  n_replicates = 2,
  seed = 102
)
stopifnot(
  inherits(views, "scscale_umi_views"),
  nrow(views$manifest) == 7L,
  sum(views$manifest$is_reference) == 1L,
  all(vapply(views$matrices, ncol, integer(1)) == ncol(counts)),
  views$reference$n == ncol(counts)
)

make_representation <- function(x, rank = 5L) {
  x <- log1p(as.matrix(x))
  x <- sweep(x, 1L, rowMeans(x), "-")
  decomposition <- svd(x, nu = 0, nv = rank)
  out <- t(sweep(
    decomposition$v[, seq_len(rank), drop = FALSE],
    2L,
    decomposition$d[seq_len(rank)],
    "*"
  ))
  colnames(out) <- colnames(x)
  out
}

representations <- lapply(views$matrices, make_representation)
representation_grid <- scscale_representation_grid(views, representations)
stopifnot(
  inherits(representation_grid, "scscale_representation_grid"),
  representation_grid$d == 5L,
  identical(
    names(representation_grid$representations),
    views$manifest$view_id
  )
)

target <- make_representation(counts + matrix(
  rpois(length(counts), lambda = 1),
  nrow = nrow(counts)
))
colnames(target) <- cells
mi_grid <- scscale_representation_mi_grid(
  representation_grid,
  target,
  n_grid = c(20, 40, 60),
  cell_replicates = 2,
  x_rank = 4,
  y_rank = 4,
  use_irlba = FALSE,
  seed = 103
)
stopifnot(
  inherits(mi_grid, "scscale_representation_mi_grid"),
  nrow(mi_grid) == nrow(views$manifest) + 4L,
  all(c("umi", "cell", "both") %in% mi_grid$calibration_axis),
  all(mi_grid$x_rank == 4L),
  all(mi_grid$y_rank == 4L),
  all(is.finite(mi_grid$I_empirical))
)

mi_grid_without_small_n <- scscale_representation_mi_grid(
  representation_grid,
  target,
  n_grid = c(40, 60),
  cell_replicates = 2,
  x_rank = 4,
  y_rank = 4,
  use_irlba = FALSE,
  seed = 103
)
shared_with_small_n <- subset(
  mi_grid,
  calibration_axis == "cell" & n == 40
)$I_empirical
shared_without_small_n <- subset(
  mi_grid_without_small_n,
  calibration_axis == "cell" & n == 40
)$I_empirical
stopifnot(isTRUE(all.equal(shared_with_small_n, shared_without_small_n)))

heldout_grid <- scscale_representation_heldout_mi_grid(
  representation_grid,
  target,
  n_grid = c(10, 20, 40),
  n_evaluation = 20,
  cell_replicates = 4,
  x_rank = 4,
  y_rank = 4,
  use_irlba = FALSE,
  seed = 106
)
heldout_without_small_n <- scscale_representation_heldout_mi_grid(
  representation_grid,
  target,
  n_grid = c(20, 40),
  n_evaluation = 20,
  cell_replicates = 4,
  x_rank = 4,
  y_rank = 4,
  use_irlba = FALSE,
  seed = 106
)
stopifnot(
  inherits(heldout_grid, "scscale_representation_heldout_mi_grid"),
  nrow(heldout_grid) == 12L,
  all(is.finite(heldout_grid$I_empirical)),
  all(heldout_grid$evaluation_n == 20L),
  all(heldout_grid$training_pool_n == 40L),
  isTRUE(all.equal(
    subset(heldout_grid, n == 20)$I_empirical,
    subset(heldout_without_small_n, n == 20)$I_empirical
  ))
)

count_target <- counts + matrix(
  rpois(length(counts), lambda = 1),
  nrow = nrow(counts),
  dimnames = dimnames(counts)
)
count_target_grid <- scscale_representation_mi_grid(
  representation_grid,
  count_target,
  n_grid = c(30, 60),
  cell_replicates = 1,
  target_input = "counts",
  x_rank = 3,
  y_rank = 3,
  use_irlba = FALSE,
  seed = 105
)
stopifnot(
  all(is.finite(count_target_grid$I_empirical)),
  identical(
    attr(count_target_grid, "representation_metadata")$target_input,
    "counts"
  )
)

fit <- suppressWarnings(scscale_effective_fit(
  mi_grid,
  weighting = "equal",
  n_starts = 2,
  seed = 104
))
fit <- scscale_effective_cell_calibrate(
  fit,
  mi_grid,
  weighting = "equal"
)
umi_curve <- scscale_umi_scaling(
  fit,
  sampling_rate = c(0.25, 0.5, 1)
)
cell_curve <- scscale_cell_scaling(fit, n = c(20, 40, 60))
joint_curve <- scscale_joint_scaling(
  fit,
  n = c(20, 60),
  sampling_rate = c(0.5, 1)
)
stopifnot(
  inherits(fit, "scscale_effective_fit"),
  "gamma" %in% names(fit$coefficients),
  nrow(umi_curve) == 3L,
  nrow(cell_curve) == 3L,
  nrow(joint_curve) == 4L,
  all(c("I_fitted", "sampling_rate") %in% names(umi_curve)),
  all(is.finite(cell_curve$I_fitted))
)

heldout_fit <- suppressWarnings(scscale_effective_cell_calibrate_B(
  suppressWarnings(scscale_effective_fit(
    mi_grid,
    weighting = "equal",
    n_starts = 2,
    seed = 107
  )),
  heldout_grid,
  weighting = "inverse_variance"
))
stopifnot(
  identical(heldout_fit$cell_mode, "B_reference"),
  heldout_fit$n_reference == 40L,
  heldout_fit$umi_n_reference == 60L,
  heldout_fit$coefficients[["B_reference"]] >= 0,
  all(is.finite(predict(heldout_fit, n = c(10, 20, 40), U = heldout_fit$U_reference)))
)
