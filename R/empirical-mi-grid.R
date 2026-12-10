scscale_empirical_inu_grid <- function(
  x,
  target,
  n_grid = NULL,
  cell_sampling_rates = c(0.125, 0.1875, 0.25, 0.375, 0.50, 0.75, 1.00),
  U_grid = NULL,
  sampling_rates = c(0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 0.85, 1.00),
  r = 10,
  n_replicates = 10,
  n_workers = 1,
  seed = 1,
  input = c("counts", "normalized"),
  target_input = input,
  target_depth = 1e4,
  count_transform = c("log1p_cpm", "pearson_residual", "log1p"),
  center = TRUE,
  scale = FALSE,
  eps = 1e-12,
  use_irlba = TRUE,
  x_rank = NULL,
  y_rank = NULL
) {
  input <- match.arg(input)
  target_input <- match.arg(target_input, choices = c("counts", "normalized"))
  count_transform <- match.arg(count_transform)
  if (!is.null(U_grid) && missing(sampling_rates)) {
    sampling_rates <- NULL
  }
  if (!is.null(n_grid) && missing(cell_sampling_rates)) {
    cell_sampling_rates <- NULL
  }
  if (is.null(n_grid) && is.null(cell_sampling_rates)) stop("Provide n_grid or cell_sampling_rates.", call. = FALSE)
  if (!is.null(n_grid) && !is.null(cell_sampling_rates)) stop("Provide only one of n_grid or cell_sampling_rates.", call. = FALSE)
  if (is.null(U_grid) && is.null(sampling_rates)) stop("Provide U_grid or sampling_rates.", call. = FALSE)
  if (!is.null(U_grid) && !is.null(sampling_rates)) stop("Provide only one of U_grid or sampling_rates.", call. = FALSE)

  x <- counts_matrix(x)
  if (is.null(colnames(x))) colnames(x) <- paste0("cell_", seq_len(ncol(x)))
  n_replicates <- as.integer(n_replicates)
  if (!is.finite(n_replicates) || n_replicates < 1L) stop("n_replicates must be positive.", call. = FALSE)
  n_workers <- as.integer(n_workers)
  if (!is.finite(n_workers) || n_workers < 1L) stop("n_workers must be positive.", call. = FALSE)

  target_is_matrix <- is.matrix(target) || inherits(target, "Matrix")
  if (target_is_matrix) {
    target <- counts_matrix(target)
    if (is.null(colnames(target))) colnames(target) <- colnames(x)
    common <- intersect(colnames(x), colnames(target))
    if (length(common) < 2L) stop("x and matrix target must share at least two cells.", call. = FALSE)
    x <- x[, common, drop = FALSE]
    target <- target[, common, drop = FALSE]
  } else {
    target <- align_vector_to_cells(target, colnames(x), "target")
  }

  if (!is.null(cell_sampling_rates)) {
    cell_sampling_rates <- sort(unique(as.numeric(cell_sampling_rates)))
    if (any(!is.finite(cell_sampling_rates) | cell_sampling_rates <= 0 | cell_sampling_rates > 1)) {
      stop("cell_sampling_rates must be in (0, 1].", call. = FALSE)
    }
    n_grid <- sort(unique(pmax(2L, as.integer(round(cell_sampling_rates * ncol(x))))))
    cell_sampling_rates <- n_grid / ncol(x)
  } else {
    n_grid <- sort(unique(as.integer(n_grid)))
    n_grid <- n_grid[is.finite(n_grid) & n_grid > 1L]
    if (!length(n_grid)) stop("n_grid must contain positive cell counts.", call. = FALSE)
    if (any(n_grid > ncol(x))) stop("n_grid cannot exceed the number of aligned cells.", call. = FALSE)
    cell_sampling_rates <- n_grid / ncol(x)
  }

  if (!is.null(sampling_rates)) {
    sampling_rates <- as.numeric(sampling_rates)
    if (any(!is.finite(sampling_rates) | sampling_rates <= 0 | sampling_rates > 1)) {
      stop("sampling_rates must be in (0, 1].", call. = FALSE)
    }
    U_grid <- sampling_rates * stats::median(colSums(x))
  } else {
    U_grid <- as.numeric(U_grid)
    if (any(!is.finite(U_grid) | U_grid <= 0)) stop("U_grid must contain positive values.", call. = FALSE)
    sampling_rates <- rep(NA_real_, length(U_grid))
  }

  total_umi <- colSums(x)
  eligible_by_u <- vector("list", length(U_grid))
  tasks <- list()
  task_i <- 0L
  for (u_i in seq_along(U_grid)) {
    U <- U_grid[[u_i]]
    rate <- sampling_rates[[u_i]]
    eligible <- if (input == "counts" && is.na(rate)) colnames(x)[total_umi >= U] else colnames(x)
    eligible_by_u[[u_i]] <- eligible
    for (n_target in n_grid) {
      if (length(eligible) < n_target) next
      for (replicate in seq_len(n_replicates)) {
        task_i <- task_i + 1L
        tasks[[task_i]] <- list(u_i = u_i, U = U, rate = rate, n_target = n_target, replicate = replicate)
      }
    }
  }
  if (!length(tasks)) stop("No grid rows were produced; check n_grid and U_grid eligibility.", call. = FALSE)

  compute_row <- function(task) {
    view_seed <- seed + task$u_i * 1000003L + task$n_target * 9176L + task$replicate
    set.seed(view_seed)
    cells <- sample(eligible_by_u[[task$u_i]], task$n_target)
    x_view <- x[, cells, drop = FALSE]
    if (input == "counts") {
      x_view <- if (is.na(task$rate)) {
        scscale_downsample_counts(x_view, U = task$U, seed = view_seed + 13L)
      } else {
        scscale_downsample_counts_fraction(x_view, fraction = task$rate, seed = view_seed + 13L)
      }
      keep <- colSums(x_view) > 0
      x_view <- x_view[, keep, drop = FALSE]
      cells <- colnames(x_view)
    }
    target_view <- if (target_is_matrix) target[, cells, drop = FALSE] else target[cells]
    mi <- scscale_empirical_mi(
      x_view,
      target_view,
      r = r,
      input = input,
      target_input = target_input,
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
      n = ncol(x_view),
      cell_sampling_rate = task$n_target / ncol(x),
      U = task$U,
      sampling_rate = task$rate,
      replicate = task$replicate,
      cell_replicate = task$replicate,
      umi_replicate = 1L,
      I_empirical = mi$mi,
      r = r,
      x_rank = mi$x_rank,
      y_rank = mi$y_rank,
      r_eff = if (is.null(mi$r_eff)) NA_integer_ else mi$r_eff,
      actual_median_umi_per_cell = if (input == "counts") stats::median(colSums(x_view)) else NA_real_,
      actual_mean_umi_per_cell = if (input == "counts") mean(colSums(x_view)) else NA_real_,
      stringsAsFactors = FALSE
    )
  }

  rows <- if (n_workers == 1L || length(tasks) == 1L) {
    lapply(tasks, compute_row)
  } else if (.Platform$OS.type == "unix") {
    parallel::mclapply(tasks, compute_row, mc.cores = min(n_workers, length(tasks)), mc.preschedule = FALSE)
  } else {
    cl <- parallel::makeCluster(min(n_workers, length(tasks)))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::parLapply(cl, tasks, compute_row)
  }
  out <- do.call(rbind, rows)
  if (is.null(out)) stop("No grid rows were produced; check n_grid and U_grid eligibility.", call. = FALSE)
  out
}

scscale_empirical_inu_grid_corrected <- function(
  x,
  target,
  batch = NULL,
  n_grid = NULL,
  cell_sampling_rates = c(0.125, 0.1875, 0.25, 0.375, 0.50, 0.75, 1.00),
  U_grid = NULL,
  sampling_rates = c(0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 0.85, 1.00),
  r = 10,
  cell_replicates = 10,
  umi_replicates = 1,
  n_workers = 1,
  correction = c("custom", "scvi"),
  correction_fun = NULL,
  correction_cache = NULL,
  correction_options = list(),
  seed = 1,
  input = c("counts", "normalized"),
  corrected_input = c("normalized", "counts"),
  target_input = input,
  target_depth = 1e4,
  count_transform = c("log1p_cpm", "pearson_residual", "log1p"),
  center = TRUE,
  scale = FALSE,
  eps = 1e-12,
  use_irlba = TRUE
) {
  correction <- match.arg(correction)
  input <- match.arg(input)
  corrected_input <- match.arg(corrected_input)
  target_input <- match.arg(target_input, choices = c("counts", "normalized"))
  count_transform <- match.arg(count_transform)
  if (correction == "scvi" && is.null(correction_fun)) {
    stop(
      "correction = 'scvi' needs a correction_fun in this build. ",
      "Use a function that runs scVI externally and returns a feature-by-cell corrected matrix.",
      call. = FALSE
    )
  }
  if (!is.function(correction_fun)) {
    stop("correction_fun must be a function for corrected empirical scaling.", call. = FALSE)
  }
  if (input != "counts") {
    stop("corrected empirical scaling requires raw counts input so UMI thinning is well-defined.", call. = FALSE)
  }
  if (!is.null(U_grid) && missing(sampling_rates)) {
    sampling_rates <- NULL
  }
  if (!is.null(n_grid) && missing(cell_sampling_rates)) {
    cell_sampling_rates <- NULL
  }
  if (is.null(n_grid) && is.null(cell_sampling_rates)) stop("Provide n_grid or cell_sampling_rates.", call. = FALSE)
  if (!is.null(n_grid) && !is.null(cell_sampling_rates)) stop("Provide only one of n_grid or cell_sampling_rates.", call. = FALSE)
  if (is.null(U_grid) && is.null(sampling_rates)) stop("Provide U_grid or sampling_rates.", call. = FALSE)
  if (!is.null(U_grid) && !is.null(sampling_rates)) stop("Provide only one of U_grid or sampling_rates.", call. = FALSE)

  x <- counts_matrix(x)
  if (is.null(colnames(x))) colnames(x) <- paste0("cell_", seq_len(ncol(x)))
  cell_replicates <- as.integer(cell_replicates)
  umi_replicates <- as.integer(umi_replicates)
  n_workers <- as.integer(n_workers)
  if (!is.finite(cell_replicates) || cell_replicates < 1L) stop("cell_replicates must be positive.", call. = FALSE)
  if (!is.finite(umi_replicates) || umi_replicates < 1L) stop("umi_replicates must be positive.", call. = FALSE)
  if (!is.finite(n_workers) || n_workers < 1L) stop("n_workers must be positive.", call. = FALSE)

  target_is_matrix <- is.matrix(target) || inherits(target, "Matrix")
  if (target_is_matrix) {
    target <- counts_matrix(target)
    if (is.null(colnames(target))) colnames(target) <- colnames(x)
    common <- intersect(colnames(x), colnames(target))
    if (length(common) < 2L) stop("x and matrix target must share at least two cells.", call. = FALSE)
    x <- x[, common, drop = FALSE]
    target <- target[, common, drop = FALSE]
  } else {
    target <- align_vector_to_cells(target, colnames(x), "target")
  }
  if (!is.null(batch)) {
    batch <- align_vector_to_cells(batch, colnames(x), "batch")
  }

  if (!is.null(cell_sampling_rates)) {
    cell_sampling_rates <- sort(unique(as.numeric(cell_sampling_rates)))
    if (any(!is.finite(cell_sampling_rates) | cell_sampling_rates <= 0 | cell_sampling_rates > 1)) {
      stop("cell_sampling_rates must be in (0, 1].", call. = FALSE)
    }
    n_grid <- sort(unique(pmax(2L, as.integer(round(cell_sampling_rates * ncol(x))))))
    cell_sampling_rates <- n_grid / ncol(x)
  } else {
    n_grid <- sort(unique(as.integer(n_grid)))
    n_grid <- n_grid[is.finite(n_grid) & n_grid > 1L]
    if (!length(n_grid)) stop("n_grid must contain positive cell counts.", call. = FALSE)
    if (any(n_grid > ncol(x))) stop("n_grid cannot exceed the number of aligned cells.", call. = FALSE)
    cell_sampling_rates <- n_grid / ncol(x)
  }

  if (!is.null(sampling_rates)) {
    sampling_rates <- as.numeric(sampling_rates)
    if (any(!is.finite(sampling_rates) | sampling_rates <= 0 | sampling_rates > 1)) {
      stop("sampling_rates must be in (0, 1].", call. = FALSE)
    }
    U_grid <- sampling_rates * stats::median(colSums(x))
  } else {
    U_grid <- as.numeric(U_grid)
    if (any(!is.finite(U_grid) | U_grid <= 0)) stop("U_grid must contain positive values.", call. = FALSE)
    sampling_rates <- rep(NA_real_, length(U_grid))
  }

  if (!is.null(correction_cache)) {
    dir.create(correction_cache, recursive = TRUE, showWarnings = FALSE)
  }

  all_rows <- list()
  row_i <- 0L
  total_umi <- colSums(x)
  for (u_i in seq_along(U_grid)) {
    U <- U_grid[[u_i]]
    rate <- sampling_rates[[u_i]]
    for (umi_replicate in seq_len(umi_replicates)) {
      view_seed <- seed + u_i * 1000003L + umi_replicate * 65537L
      cache_file <- if (is.null(correction_cache)) {
        NULL
      } else {
        file.path(correction_cache, paste0("corrected_u", u_i, "_rep", umi_replicate, ".rds"))
      }

      if (!is.null(cache_file) && file.exists(cache_file)) {
        corrected <- readRDS(cache_file)
      } else {
        x_u <- if (is.na(rate)) {
          scscale_downsample_counts(x, U = U, seed = view_seed + 13L)
        } else {
          scscale_downsample_counts_fraction(x, fraction = rate, seed = view_seed + 13L)
        }
        keep_u <- colSums(x_u) > 0
        x_u <- x_u[, keep_u, drop = FALSE]
        target_u <- if (target_is_matrix) target[, colnames(x_u), drop = FALSE] else target[colnames(x_u)]
        batch_u <- if (is.null(batch)) NULL else batch[colnames(x_u)]
        corrected <- correction_fun(
          counts = x_u,
          target = target_u,
          batch = batch_u,
          U = U,
          sampling_rate = rate,
          umi_replicate = umi_replicate,
          seed = view_seed,
          options = correction_options
        )
        corrected <- counts_matrix(corrected)
        if (is.null(colnames(corrected))) colnames(corrected) <- colnames(x_u)
        common <- intersect(colnames(corrected), colnames(x_u))
        if (length(common) < 2L) {
          stop("correction_fun must return a feature-by-cell matrix with at least two corrected cells.", call. = FALSE)
        }
        corrected <- corrected[, common, drop = FALSE]
        x_u <- x_u[, common, drop = FALSE]
        if (!is.null(cache_file)) {
          saveRDS(list(corrected = corrected, counts = x_u), cache_file)
        } else {
          corrected <- list(corrected = corrected, counts = x_u)
        }
      }
      if (is.list(corrected) && !is.null(corrected$corrected)) {
        corrected_counts <- corrected$counts
        corrected <- corrected$corrected
      } else {
        corrected_counts <- NULL
      }

      eligible <- colnames(corrected)
      for (n_target in n_grid) {
        if (length(eligible) < n_target) next
        tasks <- lapply(seq_len(cell_replicates), function(cell_replicate) {
          list(n_target = n_target, cell_replicate = cell_replicate)
        })
        compute_row <- function(task) {
          cell_seed <- view_seed + task$n_target * 9176L + task$cell_replicate
          set.seed(cell_seed)
          cells <- sample(eligible, task$n_target)
          x_view <- corrected[, cells, drop = FALSE]
          target_view <- if (target_is_matrix) target[, cells, drop = FALSE] else target[cells]
          mi <- scscale_empirical_mi(
            x_view,
            target_view,
            r = r,
            input = corrected_input,
            target_input = if (target_is_matrix) target_input else corrected_input,
            target_depth = target_depth,
            count_transform = count_transform,
            center = center,
            scale = scale,
            eps = eps,
            use_irlba = use_irlba,
            store_subspaces = FALSE
          )
          raw_view <- if (is.null(corrected_counts)) NULL else corrected_counts[, cells, drop = FALSE]
          data.frame(
            n = ncol(x_view),
            cell_sampling_rate = task$n_target / ncol(x),
            U = U,
            sampling_rate = rate,
            replicate = paste(umi_replicate, task$cell_replicate, sep = "."),
            cell_replicate = task$cell_replicate,
            umi_replicate = umi_replicate,
            correction = correction,
            I_empirical = mi$mi,
            r = r,
            r_eff = if (is.null(mi$r_eff)) NA_integer_ else mi$r_eff,
            actual_median_umi_per_cell = if (is.null(raw_view)) NA_real_ else stats::median(colSums(raw_view)),
            actual_mean_umi_per_cell = if (is.null(raw_view)) NA_real_ else mean(colSums(raw_view)),
            stringsAsFactors = FALSE
          )
        }
        rows <- if (n_workers == 1L || length(tasks) == 1L) {
          lapply(tasks, compute_row)
        } else if (.Platform$OS.type == "unix") {
          parallel::mclapply(tasks, compute_row, mc.cores = min(n_workers, length(tasks)), mc.preschedule = FALSE)
        } else {
          cl <- parallel::makeCluster(min(n_workers, length(tasks)))
          on.exit(parallel::stopCluster(cl), add = TRUE)
          parallel::parLapply(cl, tasks, compute_row)
        }
        for (row in rows) {
          row_i <- row_i + 1L
          all_rows[[row_i]] <- row
        }
      }
    }
  }

  out <- do.call(rbind, all_rows)
  if (is.null(out)) stop("No grid rows were produced; check n_grid and U_grid eligibility.", call. = FALSE)
  out
}
