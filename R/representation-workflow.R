# User-generated representation workflow for the effective scaling model.

scscale_thin_umi <- function(
  counts,
  sampling_rates = c(0.10, 0.20, 0.35, 0.50, 0.70, 0.85, 1.00),
  n_replicates = 3,
  seed = 1
) {
  counts <- counts_matrix(counts)
  if (is.null(rownames(counts))) {
    rownames(counts) <- paste0("feature_", seq_len(nrow(counts)))
  }
  if (is.null(colnames(counts))) {
    colnames(counts) <- paste0("cell_", seq_len(ncol(counts)))
  }
  if (anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts))) {
    stop("counts must have unique feature and cell names.", call. = FALSE)
  }
  if (nrow(counts) < 1L || ncol(counts) < 2L) {
    stop("counts must contain at least one feature and two cells.", call. = FALSE)
  }
  if (any(!is.finite(counts)) || any(counts < 0)) {
    stop("counts must contain finite nonnegative values.", call. = FALSE)
  }

  sampling_rates <- sort(unique(as.numeric(sampling_rates)))
  if (!length(sampling_rates) ||
      any(!is.finite(sampling_rates) |
          sampling_rates <= 0 |
          sampling_rates > 1)) {
    stop("sampling_rates must contain values in (0, 1].", call. = FALSE)
  }
  if (!any(abs(sampling_rates - 1) < sqrt(.Machine$double.eps))) {
    sampling_rates <- sort(c(sampling_rates, 1))
  }
  n_replicates <- as.integer(n_replicates)
  if (length(n_replicates) != 1L || !is.finite(n_replicates) ||
      n_replicates < 1L) {
    stop("n_replicates must be a positive integer.", call. = FALSE)
  }
  seed <- as.integer(seed)
  if (length(seed) != 1L || !is.finite(seed)) {
    stop("seed must be one finite integer.", call. = FALSE)
  }

  reference_U <- stats::median(col_sums(counts))
  matrices <- list()
  rows <- list()
  view_i <- 0L
  for (rate_i in seq_along(sampling_rates)) {
    rate <- sampling_rates[[rate_i]]
    is_reference <- abs(rate - 1) < sqrt(.Machine$double.eps)
    rate_replicates <- if (is_reference) 1L else n_replicates
    for (replicate in seq_len(rate_replicates)) {
      view_i <- view_i + 1L
      view_seed <- seed + (rate_i - 1L) * n_replicates + replicate
      view <- if (is_reference) {
        counts
      } else {
        scscale_downsample_counts_fraction(
          counts,
          fraction = rate,
          seed = view_seed
        )
      }
      view_id <- sprintf("umi_rate_%03d_rep_%02d", rate_i, replicate)
      matrices[[view_id]] <- view
      rows[[view_i]] <- data.frame(
        view_id = view_id,
        sampling_rate = rate,
        U = stats::median(col_sums(view)),
        n = ncol(view),
        umi_replicate = replicate,
        seed = view_seed,
        is_reference = is_reference,
        stringsAsFactors = FALSE
      )
    }
  }

  manifest <- do.call(rbind, rows)
  reference_index <- which(manifest$is_reference)
  out <- list(
    manifest = manifest,
    matrices = matrices,
    reference = list(
      view_id = manifest$view_id[[reference_index]],
      n = ncol(counts),
      U = reference_U,
      cells = colnames(counts),
      features = rownames(counts)
    ),
    call = match.call()
  )
  class(out) <- "scscale_umi_views"
  out
}

scscale_representation_grid <- function(
  views,
  representations,
  orientation = c("dimension_by_cell", "cell_by_dimension")
) {
  if (!inherits(views, "scscale_umi_views")) {
    stop("views must be an object returned by scscale_thin_umi().", call. = FALSE)
  }
  orientation <- match.arg(orientation)
  if (!is.list(representations) || !length(representations)) {
    stop("representations must be a non-empty list of matrices.", call. = FALSE)
  }
  view_ids <- views$manifest$view_id
  if (!is.null(names(representations)) && all(view_ids %in% names(representations))) {
    representations <- representations[view_ids]
  } else if (length(representations) != length(view_ids)) {
    stop(
      "representations must contain one matrix for every UMI view.",
      call. = FALSE
    )
  } else {
    names(representations) <- view_ids
  }

  dimensions <- integer(length(view_ids))
  checked <- vector("list", length(view_ids))
  names(checked) <- view_ids
  for (i in seq_along(view_ids)) {
    view_id <- view_ids[[i]]
    representation <- representations[[i]]
    if (!(is.matrix(representation) || inherits(representation, "Matrix"))) {
      stop("Representation ", view_id, " is not a matrix.", call. = FALSE)
    }
    representation <- as_dense_matrix(representation)
    if (orientation == "cell_by_dimension") representation <- t(representation)
    expected_cells <- colnames(views$matrices[[view_id]])
    if (is.null(colnames(representation))) {
      stop(
        "Representation ", view_id,
        " must have cell names in its columns.",
        call. = FALSE
      )
    }
    if (anyDuplicated(colnames(representation))) {
      stop("Representation ", view_id, " has duplicate cell names.", call. = FALSE)
    }
    missing_cells <- setdiff(expected_cells, colnames(representation))
    extra_cells <- setdiff(colnames(representation), expected_cells)
    if (length(missing_cells) || length(extra_cells)) {
      stop(
        "Representation ", view_id,
        " must contain exactly the cells in its UMI view.",
        call. = FALSE
      )
    }
    representation <- representation[, expected_cells, drop = FALSE]
    if (nrow(representation) < 1L || any(!is.finite(representation))) {
      stop(
        "Representation ", view_id,
        " must have at least one dimension and only finite values.",
        call. = FALSE
      )
    }
    if (is.null(rownames(representation))) {
      rownames(representation) <- paste0("dimension_", seq_len(nrow(representation)))
    }
    dimensions[[i]] <- nrow(representation)
    checked[[i]] <- representation
  }
  if (length(unique(dimensions)) != 1L) {
    stop("All representations must have the same dimension.", call. = FALSE)
  }

  out <- list(
    manifest = views$manifest,
    representations = checked,
    reference = views$reference,
    d = dimensions[[1L]],
    orientation = "dimension_by_cell",
    call = match.call()
  )
  class(out) <- "scscale_representation_grid"
  out
}

scscale_representation_mi_grid <- function(
  x,
  target,
  n_grid = NULL,
  cell_sampling_rates = NULL,
  cell_replicates = 3,
  design = c("calibration_axes", "crossed"),
  r = 10,
  x_rank = NULL,
  y_rank = NULL,
  target_input = c("representation", "counts", "normalized"),
  target_depth = 1e4,
  count_transform = c("log1p_cpm", "pearson_residual", "log1p"),
  center = TRUE,
  scale = FALSE,
  eps = 1e-12,
  use_irlba = TRUE,
  seed = 1
) {
  if (!inherits(x, "scscale_representation_grid")) {
    stop("x must be an object returned by scscale_representation_grid().", call. = FALSE)
  }
  design <- match.arg(design)
  target_input <- match.arg(target_input)
  count_transform <- match.arg(count_transform)
  n_reference <- x$reference$n
  U_reference <- x$reference$U
  if (is.null(n_grid) && is.null(cell_sampling_rates)) {
    stop("Provide n_grid or cell_sampling_rates.", call. = FALSE)
  }
  if (!is.null(n_grid) && !is.null(cell_sampling_rates)) {
    stop("Provide only one of n_grid or cell_sampling_rates.", call. = FALSE)
  }
  if (!is.null(cell_sampling_rates)) {
    cell_sampling_rates <- sort(unique(as.numeric(cell_sampling_rates)))
    if (any(!is.finite(cell_sampling_rates) |
            cell_sampling_rates <= 0 |
            cell_sampling_rates > 1)) {
      stop("cell_sampling_rates must be in (0, 1].", call. = FALSE)
    }
    n_grid <- as.integer(round(cell_sampling_rates * n_reference))
  }
  n_grid <- sort(unique(c(as.integer(n_grid), n_reference)))
  if (any(!is.finite(n_grid) | n_grid < 2L | n_grid > n_reference)) {
    stop("n_grid must be between 2 and the reference cell count.", call. = FALSE)
  }
  cell_replicates <- as.integer(cell_replicates)
  if (length(cell_replicates) != 1L || !is.finite(cell_replicates) ||
      cell_replicates < 1L) {
    stop("cell_replicates must be a positive integer.", call. = FALSE)
  }

  target_is_matrix <- is.matrix(target) || inherits(target, "Matrix")
  if (target_is_matrix) {
    target <- as_dense_matrix(target)
    if (is.null(colnames(target)) || anyDuplicated(colnames(target))) {
      stop("Matrix target must have unique cell names in its columns.", call. = FALSE)
    }
    missing_target <- setdiff(x$reference$cells, colnames(target))
    if (length(missing_target)) {
      stop("target is missing ", length(missing_target), " reference cells.", call. = FALSE)
    }
  } else {
    target <- align_vector_to_cells(target, x$reference$cells, "target")
  }

  reference_id <- x$reference$view_id
  tasks <- list()
  task_i <- 0L
  add_task <- function(view_id, n, cell_replicate, calibration_axis) {
    task_i <<- task_i + 1L
    tasks[[task_i]] <<- list(
      view_id = view_id,
      n = n,
      cell_replicate = cell_replicate,
      calibration_axis = calibration_axis
    )
  }

  if (design == "calibration_axes") {
    for (view_id in x$manifest$view_id) {
      axis <- if (identical(view_id, reference_id)) "both" else "umi"
      add_task(view_id, n_reference, 1L, axis)
    }
    for (n_value in n_grid[n_grid < n_reference]) {
      for (cell_replicate in seq_len(cell_replicates)) {
        add_task(reference_id, n_value, cell_replicate, "cell")
      }
    }
  } else {
    for (view_id in x$manifest$view_id) {
      is_reference_view <- identical(view_id, reference_id)
      for (n_value in n_grid) {
        repeats <- if (n_value == n_reference) 1L else cell_replicates
        for (cell_replicate in seq_len(repeats)) {
          axis <- if (n_value == n_reference && is_reference_view) {
            "both"
          } else if (n_value == n_reference) {
            "umi"
          } else if (is_reference_view) {
            "cell"
          } else {
            "validation"
          }
          add_task(view_id, n_value, cell_replicate, axis)
        }
      }
    }
  }

  compute_task <- function(task) {
    manifest_row <- x$manifest[x$manifest$view_id == task$view_id, , drop = FALSE]
    representation <- x$representations[[task$view_id]]
    cells <- colnames(representation)
    if (task$n < length(cells)) {
      view_index <- match(task$view_id, x$manifest$view_id)
      task_seed <- (
        as.double(seed) +
          view_index * 1000003 +
          task$n * 9176 +
          task$cell_replicate * 1009
      ) %% (.Machine$integer.max - 1)
      set.seed(as.integer(task_seed) + 1L)
      cells <- sample(cells, task$n)
    }
    representation <- representation[, cells, drop = FALSE]
    target_view <- if (target_is_matrix) {
      target[, cells, drop = FALSE]
    } else {
      target[cells]
    }
    mi <- scscale_empirical_mi(
      representation,
      target_view,
      r = r,
      input = "representation",
      target_input = if (target_is_matrix) target_input else "representation",
      target_depth = target_depth,
      count_transform = count_transform,
      center = center,
      scale = scale,
      eps = eps,
      use_irlba = use_irlba,
      store_subspaces = FALSE,
      x_rank = x_rank,
      y_rank = y_rank
    )
    data.frame(
      view_id = task$view_id,
      calibration_axis = task$calibration_axis,
      n = length(cells),
      cell_sampling_rate = length(cells) / n_reference,
      U = manifest_row$U,
      sampling_rate = manifest_row$sampling_rate,
      umi_replicate = manifest_row$umi_replicate,
      cell_replicate = task$cell_replicate,
      I_empirical = mi$mi,
      r = r,
      x_rank = mi$x_rank,
      y_rank = mi$y_rank,
      r_eff = mi$r_eff,
      stringsAsFactors = FALSE
    )
  }
  rows <- lapply(tasks, compute_task)
  out <- do.call(rbind, rows)
  attr(out, "representation_metadata") <- list(
    d = x$d,
    n_reference = n_reference,
    U_reference = U_reference,
    reference_view_id = reference_id,
    design = design,
    target_input = if (target_is_matrix) target_input else "vector"
  )
  class(out) <- c("scscale_representation_mi_grid", "data.frame")
  out
}

scscale_heldout_inverse_sqrt <- function(matrix, relative_floor = 1e-8) {
  decomposition <- eigen(matrix, symmetric = TRUE)
  largest <- max(decomposition$values)
  if (!is.finite(largest) || largest <= 0) {
    stop("Cannot whiten a degenerate held-out covariance matrix.", call. = FALSE)
  }
  floor <- largest * relative_floor
  values <- pmax(decomposition$values, floor)
  decomposition$vectors %*%
    diag(1 / sqrt(values), nrow = length(values)) %*%
    t(decomposition$vectors)
}

scscale_heldout_cca_fit <- function(x, y, rank, relative_floor = 1e-8) {
  mean_x <- colMeans(x)
  mean_y <- colMeans(y)
  x_centered <- sweep(x, 2L, mean_x, "-")
  y_centered <- sweep(y, 2L, mean_y, "-")
  denominator <- nrow(x) - 1
  covariance_x <- crossprod(x_centered) / denominator
  covariance_y <- crossprod(y_centered) / denominator
  covariance_xy <- crossprod(x_centered, y_centered) / denominator
  whiten_x <- scscale_heldout_inverse_sqrt(covariance_x, relative_floor)
  whiten_y <- scscale_heldout_inverse_sqrt(covariance_y, relative_floor)
  decomposition <- svd(
    whiten_x %*% covariance_xy %*% whiten_y,
    nu = rank,
    nv = rank
  )
  list(
    mean_x = mean_x,
    mean_y = mean_y,
    direction_x = whiten_x %*% decomposition$u[, seq_len(rank), drop = FALSE],
    direction_y = whiten_y %*% decomposition$v[, seq_len(rank), drop = FALSE]
  )
}

scscale_heldout_cca_mi <- function(fit, x, y, eps = 1e-10) {
  scores_x <- sweep(x, 2L, fit$mean_x, "-") %*% fit$direction_x
  scores_y <- sweep(y, 2L, fit$mean_y, "-") %*% fit$direction_y
  paired_rho <- diag(stats::cor(scores_x, scores_y))
  if (any(!is.finite(paired_rho))) {
    stop("Held-out canonical correlations are not finite.", call. = FALSE)
  }
  rho2 <- pmin(pmax(paired_rho^2, 0), 1 - eps)
  list(mi = -0.5 * sum(log1p(-rho2)), rho2 = rho2)
}

scscale_representation_heldout_mi_grid <- function(
  x,
  target,
  n_grid,
  n_evaluation = NULL,
  evaluation_cells = NULL,
  cell_replicates = 50,
  r = 10,
  x_rank = NULL,
  y_rank = NULL,
  target_input = c("representation", "counts", "normalized"),
  target_depth = 1e4,
  count_transform = c("log1p_cpm", "pearson_residual", "log1p"),
  center = TRUE,
  scale = FALSE,
  relative_floor = 1e-8,
  eps = 1e-10,
  use_irlba = TRUE,
  seed = 1
) {
  if (!inherits(x, "scscale_representation_grid")) {
    stop("x must be an object returned by scscale_representation_grid().", call. = FALSE)
  }
  if (!(is.matrix(target) || inherits(target, "Matrix"))) {
    stop("Held-out CCA currently requires a matrix target.", call. = FALSE)
  }
  target_input <- match.arg(target_input)
  count_transform <- match.arg(count_transform)
  cells <- x$reference$cells
  target <- counts_matrix(target)
  if (is.null(colnames(target)) || anyDuplicated(colnames(target))) {
    stop("target must have unique cell names in its columns.", call. = FALSE)
  }
  missing_target <- setdiff(cells, colnames(target))
  if (length(missing_target)) {
    stop("target is missing ", length(missing_target), " reference cells.", call. = FALSE)
  }
  target <- target[, cells, drop = FALSE]

  reference <- x$representations[[x$reference$view_id]][, cells, drop = FALSE]
  source_matrix <- scscale_standardize_rows(
    as_dense_matrix(reference),
    center = center,
    scale = scale
  )
  target_matrix <- if (target_input == "counts") {
    scscale_normalize_counts(
      target,
      target_depth = target_depth,
      count_transform = count_transform,
      center = center,
      scale = scale
    )
  } else if (target_input == "representation") {
    scscale_standardize_rows(
      as_dense_matrix(target),
      center = center,
      scale = scale
    )
  } else {
    as_dense_matrix(target)
  }
  x_rank <- if (is.null(x_rank)) r else as.integer(x_rank)
  y_rank <- if (is.null(y_rank)) r else as.integer(y_rank)
  if (length(x_rank) != 1L || length(y_rank) != 1L ||
      !is.finite(x_rank) || !is.finite(y_rank) ||
      x_rank < 1L || y_rank < 1L) {
    stop("x_rank and y_rank must be positive scalar integers.", call. = FALSE)
  }
  x_rank <- min(x_rank, nrow(source_matrix), length(cells) - 1L)
  y_rank <- min(y_rank, nrow(target_matrix), length(cells) - 1L)
  x_subspace <- right_singular_vectors(
    source_matrix,
    r = x_rank,
    use_irlba = use_irlba
  )
  y_subspace <- right_singular_vectors(
    target_matrix,
    r = y_rank,
    use_irlba = use_irlba
  )
  cca_rank <- min(ncol(x_subspace), ncol(y_subspace))

  seed <- as.integer(seed)
  if (length(seed) != 1L || !is.finite(seed)) {
    stop("seed must be one finite integer.", call. = FALSE)
  }
  if (is.null(evaluation_cells)) {
    if (is.null(n_evaluation)) n_evaluation <- floor(length(cells) / 4L)
    n_evaluation <- as.integer(n_evaluation)
    if (length(n_evaluation) != 1L || !is.finite(n_evaluation) ||
        n_evaluation < 2L || n_evaluation > length(cells) - 2L) {
      stop("n_evaluation must leave at least two training cells.", call. = FALSE)
    }
    set.seed(seed)
    evaluation_cells <- sample(cells, n_evaluation)
  } else {
    evaluation_cells <- as.character(evaluation_cells)
    if (length(evaluation_cells) < 2L || anyDuplicated(evaluation_cells) ||
        !all(evaluation_cells %in% cells)) {
      stop("evaluation_cells must contain at least two unique reference cells.", call. = FALSE)
    }
    n_evaluation <- length(evaluation_cells)
  }
  training_cells <- cells[!cells %in% evaluation_cells]
  n_training <- length(training_cells)
  n_grid <- sort(unique(c(as.integer(n_grid), n_training)))
  if (!length(n_grid) || any(!is.finite(n_grid) | n_grid < 2L | n_grid > n_training)) {
    stop("n_grid must be between 2 and the training-pool size.", call. = FALSE)
  }
  cell_replicates <- as.integer(cell_replicates)
  if (length(cell_replicates) != 1L || !is.finite(cell_replicates) ||
      cell_replicates < 1L) {
    stop("cell_replicates must be a positive integer.", call. = FALSE)
  }
  if (!is.finite(relative_floor) || relative_floor <= 0 ||
      !is.finite(eps) || eps <= 0 || eps >= 1) {
    stop("relative_floor and eps must be valid positive numerical tolerances.", call. = FALSE)
  }

  rows <- vector("list", cell_replicates * length(n_grid))
  row_i <- 0L
  for (replicate in seq_len(cell_replicates)) {
    replicate_seed <- (
      as.double(seed) + replicate * 1000003
    ) %% (.Machine$integer.max - 1)
    set.seed(as.integer(replicate_seed) + 1L)
    permutation <- sample(training_cells)
    for (n in n_grid) {
      selected <- permutation[seq_len(n)]
      fit <- scscale_heldout_cca_fit(
        x_subspace[selected, , drop = FALSE],
        y_subspace[selected, , drop = FALSE],
        rank = cca_rank,
        relative_floor = relative_floor
      )
      evaluated <- scscale_heldout_cca_mi(
        fit,
        x_subspace[evaluation_cells, , drop = FALSE],
        y_subspace[evaluation_cells, , drop = FALSE],
        eps = eps
      )
      row_i <- row_i + 1L
      rows[[row_i]] <- data.frame(
        view_id = x$reference$view_id,
        calibration_axis = "cell",
        n = n,
        cell_sampling_rate = n / n_training,
        U = x$reference$U,
        sampling_rate = 1,
        umi_replicate = 1L,
        cell_replicate = replicate,
        I_empirical = evaluated$mi,
        r = cca_rank,
        x_rank = ncol(x_subspace),
        y_rank = ncol(y_subspace),
        r_eff = cca_rank,
        evaluation_n = n_evaluation,
        training_pool_n = n_training,
        stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, rows)
  attr(out, "heldout_metadata") <- list(
    d = x$d,
    U_reference = x$reference$U,
    umi_n_reference = x$reference$n,
    training_pool_n = n_training,
    evaluation_n = n_evaluation,
    evaluation_cells = evaluation_cells,
    training_cells = training_cells,
    x_rank = ncol(x_subspace),
    y_rank = ncol(y_subspace),
    cca_rank = cca_rank,
    target_input = target_input,
    sampling = "CCA directions learned on nested training cells; MI measured on fixed held-out cells"
  )
  class(out) <- c("scscale_representation_heldout_mi_grid", "data.frame")
  out
}
