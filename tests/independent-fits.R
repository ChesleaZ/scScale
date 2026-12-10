library(scScale)
z <- data.frame(n=c(100,200,500,1000,2000,10000))
z$I_empirical <- 3-.7*log1p(150/z$n)
f <- scscale_empirical_fit(z,'cell')
stopifnot(max(abs(predict(f,z)-z$I_empirical))<1e-6, f$metrics$r_squared>1-1e-10)
stopifnot(max(abs(coef(f)-c(I_infinity=3,C=.7,B=150)))<.01)
constant <- z; constant$I_empirical <- 2
stopifnot(is.na(scscale_empirical_fit(constant,'cell')$metrics$r_squared))
x <- matrix(seq_len(24),nrow=3); b <- rep(c('a','b'),each=4)
r <- scscale_batch_center(x,b)
expected <- t(qr.resid(qr(model.matrix(~0+factor(b))),t(x)))
stopifnot(max(abs(r-expected))<1e-12)
stopifnot(max(abs(r[,1:4]%*%rep(1,4)))<1e-12)
# Input validation must not silently discard bad measurements.
stopifnot(inherits(try(scscale_empirical_fit(transform(z,n=NA_real_),'cell'),silent=TRUE),'try-error'))
data(combat_s1)
q <- scscale_spike_calibrate(combat_s1$calibration)
stopifnot(max(abs(q$q_r_squared[1:6]-combat_s1$expected_components$r2))<1e-10)
stopifnot(max(abs(q$q_intercept_a[1:6]-combat_s1$expected_components$intercept))<1e-8)

# Unequal replicate counts must not reweight the affine spike-depth fit.
c <- data.frame(component=1,U=c(10,10,20,30),fraction=c(.1,.1,.2,.3),q_X=c(2,4,5,7))
a <- scscale_spike_calibrate(c)
stopifnot(abs(a$q_intercept_a-1)<1e-12,abs(a$q_slope_b-.2)<1e-12)
