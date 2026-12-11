# Independent empirical fits of manuscript Equations 2--4.
scscale_r_squared <- function(y, fitted) {
  sst <- sum((y - mean(y))^2)
  tolerance <- 1e-12 * length(y) * max(1, max(abs(y)))^2
  if (sst <= tolerance) NA_real_ else 1 - sum((y - fitted)^2) / sst
}

scscale_empirical_fit <- function(data, axis = c("umi", "cell", "batch"),
  x_col = NULL, mi_col = "I_empirical", level_col = NULL,
  weighting = NULL, n_starts = 30L, seed = 1,
  A_bounds = c(1e-12, 1e12), D_bounds = c(0, 1e12),
  control = list(maxit = 10000)) {
  axis <- match.arg(axis)
  if (is.null(x_col)) x_col <- switch(axis, umi="U", cell="n", batch="B")
  data <- as.data.frame(data)
  required <- c(x_col, mi_col, level_col)
  if (!all(required %in% names(data))) stop("Missing input columns.", call.=FALSE)
  x <- data[[x_col]]; y <- data[[mi_col]]
  if (!is.numeric(x) || !is.numeric(y) || !length(x) ||
      any(!is.finite(x)) || any(!is.finite(y)) ||
      any(x < switch(axis, umi=0, cell=.Machine$double.xmin, batch=1)))
    stop("Supply finite numeric observations and valid axis values.", call.=FALSE)
  if (!is.null(level_col) && anyNA(data[[level_col]])) stop("Missing level labels.",call.=FALSE)
  if (is.null(weighting)) weighting <- if(axis=="batch") "equal_replicate" else "inverse_variance"
  weighting <- match.arg(weighting,c("inverse_variance","equal","equal_replicate"))
  if (axis=="batch" && weighting=="inverse_variance")
    stop("Batch fits use equal replicate weights.",call.=FALSE)
  if (axis=="batch") weighting <- "equal_replicate"
  valid_bounds <- function(b,zero=FALSE) length(b)==2L && all(is.finite(b)) && b[1]>=0 &&
    (zero || b[1]>0) && b[2]>b[1]
  if (!valid_bounds(A_bounds) || !valid_bounds(D_bounds,TRUE))
    stop("Supply increasing positive A_bounds and nonnegative D_bounds.",call.=FALSE)
  if(length(n_starts)!=1L || !is.finite(n_starts) || n_starts<1 || n_starts!=as.integer(n_starts))
    stop("n_starts must be a positive integer.",call.=FALSE)
  levels <- sort(unique(x))
  if(length(levels)<if(axis=="umi")4L else 3L) stop("Too few distinct axis levels.",call.=FALSE)
  calibration <- do.call(rbind,lapply(levels,function(v) {
    yy <- y[x==v]
    data.frame(x=v,I_mean=mean(yy),I_variance=if(length(yy)>1) stats::var(yy)/length(yy) else NA_real_,n_replicates=length(yy))
  }))
  calibration$weight <- if(weighting=="equal_replicate") calibration$n_replicates else 1
  used <- if(weighting=="equal_replicate") weighting else "equal"
  variance_floor <- NA_real_
  if(weighting=="inverse_variance" && all(is.finite(calibration$I_variance)) && any(calibration$I_variance>0)) {
    variance_floor <- max(.05*stats::median(calibration$I_variance[calibration$I_variance>0]),.Machine$double.eps)
    calibration$weight <- 1/pmax(calibration$I_variance,variance_floor)
    calibration$weight <- calibration$weight/mean(calibration$weight)
    used <- "inverse_variance"
  }
  xx <- calibration$x; yy <- calibration$I_mean; w <- calibration$weight
  scale_x <- max(xx)
  # Conditional weighted linear regression solves the intercept and C >= 0.
  # Shape parameters are optimized independently for each axis.
  profile <- function(par,details=FALSE) {
    A <- exp(par[1]); D <- if(axis=="umi") scale_x*expm1(par[2]) else 0
    g <- switch(axis,cell=log1p(A/xx),umi=log1p(A/(xx+D)),batch=log1p(A*(xx-1)))
    if(any(!is.finite(g)) || max(g)<=0) return(if(details) NULL else .Machine$double.xmax/1e100)
    h <- g/max(g); hb <- stats::weighted.mean(h,w); yb <- stats::weighted.mean(yy,w)
    # All laws are intercept - C*g; g decreases with resources except for batch.
    ss <- sum(w*(h-hb)^2)
    amp <- if(ss>0) max(0,-sum(w*(h-hb)*(yy-yb))/ss) else 0
    intercept <- yb+amp*hb; fitted <- intercept-amp*h
    objective <- sum(w*(yy-fitted)^2)
    if(!details) return(objective)
    cf <- if(axis=="batch") c(I_B1=intercept,C=amp/max(g),A=A) else c(I_infinity=intercept,C=amp/max(g),A=A)
    if(axis=="umi") cf <- c(cf,D=D)
    list(coefficients=cf,objective=objective,par=par)
  }
  grid <- seq(log(A_bounds[1]),log(A_bounds[2]),length.out=401)
  if(axis!="umi") {
    values <- vapply(grid,profile,numeric(1))
    ii <- which(values[2:400]<=values[1:399] & values[2:400]<=values[3:401])+1L
    candidates <- unique(c(grid[c(1,401,which.min(values))],vapply(ii,function(i)
      stats::optimize(profile,c(grid[i-1],grid[i+1]),tol=1e-10)$minimum,numeric(1))))
    best <- profile(candidates[which.min(vapply(candidates,profile,numeric(1)))],TRUE)
    convergence <- 0L
  } else {
    # D=0 is explicitly included when the observed U values are positive.
    lower <- c(grid[1],log1p(D_bounds[1]/scale_x))
    upper <- c(grid[401],log1p(D_bounds[2]/scale_x))
    if(any(xx==0) && lower[2]==0) lower[2] <- 1e-12
    starts <- expand.grid(logA=seq(max(lower[1],log(scale_x)-8),min(upper[1],log(scale_x)+8),length.out=6),
      logD=log1p(c(0,.001,.01,.1,1)))
    starts <- as.matrix(starts)
    starts <- t(apply(starts,1,function(p)pmin(upper,pmax(lower,p))))
    if(n_starts>nrow(starts)) {
      had_seed <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
      if(had_seed) old_seed <- get(".Random.seed",envir=.GlobalEnv)
      on.exit(if(had_seed) assign(".Random.seed",old_seed,envir=.GlobalEnv) else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
      set.seed(seed)
      starts <- rbind(starts,t(replicate(n_starts-nrow(starts),stats::runif(2,lower,upper))))
    }
    starts <- starts[unique(round(seq(1,nrow(starts),length.out=n_starts))),,drop=FALSE]
    fits <- lapply(seq_len(nrow(starts)),function(i) stats::optim(starts[i,],profile,
      method="L-BFGS-B",lower=lower,upper=upper,control=control))
    candidates <- which(vapply(fits,function(f)f$convergence==0L && is.finite(f$value),logical(1)))
    if(!length(candidates)) stop("No UMI starting value converged; inspect the data or optimizer controls.",call.=FALSE)
    best_opt <- fits[[candidates[which.min(vapply(fits[candidates],function(f)f$value,numeric(1)))]]]
    bounded <- function(p) if(any(p<lower) || any(p>upper)) .Machine$double.xmax/1e100 else profile(p)
    refined <- stats::optim(best_opt$par,bounded,method="Nelder-Mead",
      control=list(maxit=control$maxit,reltol=1e-14))
    if(refined$convergence==0L && is.finite(refined$value) && refined$value<=best_opt$value) best_opt <- refined
    best <- profile(best_opt$par,TRUE); convergence <- best_opt$convergence
  }
  boundary <- function(v,b) if(abs(v-b[1])<=1e-6*max(abs(b[1]),1e-12)) "lower" else
    if(abs(v-b[2])<=1e-6*max(abs(b[2]),1e-12)) "upper" else "none"
  diagnostics <- list(convergence=convergence,A_boundary=boundary(best$coefficients['A'],A_bounds))
  if(axis=="umi") diagnostics$D_boundary <- boundary(best$coefficients['D'],D_bounds)
  out <- structure(list(axis=axis,coefficients=best$coefficients,x_col=x_col,
    weighting=used,variance_floor=variance_floor,diagnostics=diagnostics,
    bounds=list(A=A_bounds,D=if(axis=="umi")D_bounds else NULL),call=match.call()),class="scscale_empirical_fit")
  calibration$I_fitted <- stats::predict(out,calibration$x)
  calibration$residual <- calibration$I_mean-calibration$I_fitted
  out$calibration <- calibration
  group <- if(is.null(level_col)) x else data[[level_col]]
  scoring <- do.call(rbind,lapply(split(seq_along(x),group),function(i)
    data.frame(x=mean(x[i]),I_mean=mean(y[i]))))
  scoring$I_fitted <- stats::predict(out,scoring$x); out$scoring <- scoring
  out$metrics <- data.frame(r_squared=scscale_r_squared(scoring$I_mean,scoring$I_fitted),
    rmse=sqrt(mean((scoring$I_mean-scoring$I_fitted)^2)),n_levels=nrow(scoring),
    replicate_r_squared=scscale_r_squared(y,stats::predict(out,x)),
    weighted_rss=if(used=="equal_replicate")sum((y-stats::predict(out,x))^2) else sum(calibration$weight*calibration$residual^2))
  out
}

predict.scscale_empirical_fit <- function(object,newdata,...) {
  x <- if(is.data.frame(newdata)) newdata[[object$x_col]] else newdata
  if(!is.numeric(x) || !length(x) || any(!is.finite(x)) ||
     any(x<switch(object$axis,umi=0,cell=.Machine$double.xmin,batch=1)))
    stop("Supply valid numeric prediction values or the fitted axis column.",call.=FALSE)
  cf <- object$coefficients
  if(!"A" %in% names(cf)) stop("Legacy empirical fit: refit with scScale >= 0.2.0.",call.=FALSE)
  if(object$axis=="umi" && any(x+cf['D']<=0)) stop("UMI predictions require U + D > 0.",call.=FALSE)
  unname(switch(object$axis,
    cell=cf['I_infinity']-cf['C']*log1p(cf['A']/x),
    umi=cf['I_infinity']-cf['C']*log1p(cf['A']/(x+cf['D'])),
    batch=cf['I_B1']-cf['C']*log1p(cf['A']*(x-1))))
}
coef.scscale_empirical_fit <- function(object,...) object$coefficients
print.scscale_empirical_fit <- function(x,...) {
  cat("Independent",x$axis,"empirical scScale fit (manuscript Equations 2--4)\n")
  print(x$coefficients);print(x$metrics);invisible(x)
}
