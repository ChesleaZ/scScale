# Internal batch-law engine; preserved numerical method from scScale 0.0.6.
scscale_fit_batch_internal <-
function (data, B_col = "B", mi_col = "I_empirical", n, start = NULL, 
    n_starts = 12L, control = list(maxit = 20000)) 
{
    if (length(n) != 1L || !is.finite(n) || n <= 0) {
        stop("n must be one positive finite total cell count.", 
            call. = FALSE)
    }
    df <- scscale_clean_scaling_data(data, B_col, mi_col)
    B <- df[[B_col]]
    y <- df[[mi_col]]
    if (any(B < 1)) 
        stop("Batch counts must be at least one.", call. = FALSE)
    if (length(unique(B)) < 3L) {
        stop("At least three distinct batch counts are required.", 
            call. = FALSE)
    }
    n_starts <- as.integer(n_starts)
    if (!is.finite(n_starts) || n_starts < 1L) {
        stop("n_starts must be a positive integer.", call. = FALSE)
    }
    grouped <- stats::aggregate(y, list(B = B), mean)
    names(grouped)[[2]] <- "I_mean"
    grouped <- grouped[order(grouped$B), , drop = FALSE]
    y_span <- max(diff(range(grouped$I_mean)), stats::sd(y), 
        0.0001, na.rm = TRUE)
    x <- (B - 1)/n
    x_group <- (grouped$B - 1)/n
    default_A <- unique(pmax(n/pmax(c(min(B), stats::median(B), 
        max(B)) - 1, 1), .Machine$double.eps))
    A_candidates <- sort(unique(as.numeric(outer(default_A, c(0.10000000000000001, 
        1, 10)))))
    if (!is.null(start$A_B)) 
        A_candidates <- unique(c(start$A_B, A_candidates))
    A_candidates <- A_candidates[is.finite(A_candidates) & A_candidates > 
        0]
    if (!length(A_candidates)) 
        A_candidates <- n/max(stats::median(B) - 1, 1)
    if (length(A_candidates) < n_starts) {
        A_candidates <- exp(seq(log(min(A_candidates)/3), log(max(A_candidates) * 
            3), length.out = n_starts))
    }
    else {
        A_candidates <- A_candidates[unique(round(seq(1, length(A_candidates), 
            length.out = n_starts)))]
    }
    make_start <- function(A_B) {
        denominator <- log1p(A_B * max(x_group)) - log1p(A_B * 
            min(x_group))
        observed_drop <- grouped$I_mean[[1]] - grouped$I_mean[[nrow(grouped)]]
        C_B <- if (is.finite(denominator) && denominator > 0 && 
            observed_drop > 0) {
            observed_drop/denominator
        }
        else {
            y_span
        }
        C_B <- max(C_B, 9.9999999999999995e-07)
        I_B1 <- grouped$I_mean[[1]] + C_B * log1p(A_B * min(x_group))
        c(I_B1 = max(I_B1, 9.9999999999999995e-07), C_B = C_B, 
            A_B = A_B)
    }
    starts <- lapply(A_candidates, make_start)
    if (!is.null(start)) {
        supplied <- utils::modifyList(as.list(starts[[1]]), start)
        supplied <- unlist(supplied[c("I_B1", "C_B", "A_B")])
        if (all(is.finite(supplied) & supplied > 0)) 
            starts <- c(list(supplied), starts)
    }
    unpack <- function(par) {
        values <- exp(par)
        names(values) <- c("I_B1", "C_B", "A_B")
        values
    }
    objective <- function(par) {
        p <- unpack(par)
        fitted <- p[["I_B1"]] - p[["C_B"]] * log1p(p[["A_B"]] * 
            x)
        sum((y - fitted)^2)
    }
    fits <- lapply(starts, function(candidate) {
        stats::optim(log(as.numeric(candidate)), objective, method = "Nelder-Mead", 
            control = control)
    })
    objectives <- vapply(fits, function(fit) fit$value, numeric(1))
    all_coefficients <- t(vapply(fits, function(fit) unpack(fit$par), 
        numeric(3)))
    best <- fits[[which.min(objectives)]]
    coefficients <- unpack(best$par)
    fitted <- scscale_empirical_batch_curve(B, n, coefficients[["I_B1"]], 
        coefficients[["C_B"]], coefficients[["A_B"]])
    metrics <- scscale_scaling_fit_metrics(y, fitted, length(coefficients))
    tss <- sum((y - mean(y))^2)
    metrics$r_squared <- if (tss > 0) 
        1 - metrics$rss/tss
    else NA_real_
    metrics$aicc <- if (metrics$n > length(coefficients) + 1L && 
        is.finite(metrics$aic)) {
        metrics$aic + 2 * length(coefficients) * (length(coefficients) + 
            1)/(metrics$n - length(coefficients) - 1)
    }
    else {
        NA_real_
    }
    has_B1 <- any(B == 1)
    asymptotic_rss <- NA_real_
    improvement_over_asymptote <- NA_real_
    upper_bound_identified <- has_B1
    if (!has_B1) {
        limiting_fit <- stats::lm.fit(cbind(1, log(B - 1)), y)
        limiting_fitted <- as.vector(cbind(1, log(B - 1)) %*% 
            limiting_fit$coefficients)
        asymptotic_rss <- sum((y - limiting_fitted)^2)
        improvement_over_asymptote <- max(asymptotic_rss - metrics$rss, 
            0)/max(asymptotic_rss, .Machine$double.eps)
        upper_bound_identified <- is.finite(improvement_over_asymptote) && 
            improvement_over_asymptote > 0.0001
    }
    identifiability <- list(observed_B_min = min(B), observed_B_max = max(B), 
        has_B1 = has_B1, asymptotic_rss = asymptotic_rss, relative_improvement_over_asymptote = improvement_over_asymptote, 
        A_B_identified = upper_bound_identified, I_B1_identified = upper_bound_identified, 
        criterion = if (has_B1) {
            "B = 1 directly observed"
        } else {
            "relative RSS improvement over the A_B -> infinity limit exceeds 1e-4"
        })
    if (!upper_bound_identified) {
        warning("A_B and I_B1 are weakly identified: the fitted curve is indistinguishable ", 
            "from its A_B -> infinity limit over the observed batch counts. Add B = 1 ", 
            "data or constrain A_B before interpreting the one-batch upper bound.", 
            call. = FALSE)
    }
    out <- list(call = match.call(), model = "batch", formula = "I(B) = I_B1 - C_B * log(1 + A_B * (B - 1) / n)", 
        coefficients = coefficients, fixed = c(n = n), data = df, 
        fitted = fitted, residuals = y - fitted, metrics = metrics, 
        convergence = best$convergence, objective = best$value, 
        columns = list(B = B_col, mi = mi_col), n_starts = length(fits), 
        all_objectives = objectives, all_coefficients = all_coefficients, 
        identifiability = identifiability)
    class(out) <- "scscale_empirical_batch_fit"
    out
}
scscale_clean_scaling_data <-
function (data, x_cols, y_col) 
{
    if (!is.data.frame(data)) 
        data <- as.data.frame(data)
    needed <- c(x_cols, y_col)
    missing <- setdiff(needed, names(data))
    if (length(missing)) {
        stop("data is missing required columns: ", paste(missing, 
            collapse = ", "), call. = FALSE)
    }
    out <- data[, needed, drop = FALSE]
    for (nm in needed) out[[nm]] <- as.numeric(out[[nm]])
    keep <- stats::complete.cases(out)
    for (nm in x_cols) keep <- keep & is.finite(out[[nm]]) & 
        out[[nm]] > 0
    keep <- keep & is.finite(out[[y_col]])
    out <- out[keep, , drop = FALSE]
    if (nrow(out) < 3L) 
        stop("at least three complete positive observations are required.", 
            call. = FALSE)
    out
}
scscale_empirical_batch_curve <-
function (B, n, I_B1, C_B, A_B) 
{
    B <- as.numeric(B)
    n <- as.numeric(n)
    if (length(n) == 1L) 
        n <- rep(n, length(B))
    if (length(B) != length(n)) {
        stop("B and n must have compatible lengths.", call. = FALSE)
    }
    if (any(!is.finite(B) | B < 1) || any(!is.finite(n) | n <= 
        0)) {
        stop("B must be at least one and n must be positive.", 
            call. = FALSE)
    }
    I_B1 - C_B * log1p(A_B * (B - 1)/n)
}
scscale_scaling_fit_metrics <-
function (y, fitted, k) 
{
    residual <- y - fitted
    rss <- sum(residual^2)
    n <- length(y)
    data.frame(n = n, df = max(n - k, 0L), rss = rss, rmse = sqrt(mean(residual^2)), 
        mae = mean(abs(residual)), aic = if (n > 0L && rss > 
            0) 
            n * log(rss/n) + 2 * k
        else NA_real_)
}
