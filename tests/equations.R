library(scScale)
# Independently generated exact equations, including a nonzero UMI offset.
for (offset in c(0,80,400)) {
 z <- data.frame(U=c(25,50,100,200,400,800,1500,2500,4000,8000))
 z$I_empirical <- 5-.8*log(1+700/(z$U+offset))
 f <- scscale_empirical_fit(z,'umi')
 stopifnot(identical(names(coef(f)),c('I_infinity','C','A','D')),
   max(abs(predict(f,z)-z$I_empirical))<1e-5,
   max(abs(predict(f,c(10,12000))-(5-.8*log(1+700/(c(10,12000)+offset)))))<1e-4,
   abs(coef(f)['D']-offset)<.05)
}
# U=0 is allowed only with a positive fitted offset; invalid data fail explicitly.
z <- data.frame(U=c(0,20,50,100,300,1000,3000,10000))
z$I_empirical <- 4-.7*log(1+500/(z$U+60))
f <- scscale_empirical_fit(z,'umi')
stopifnot(max(abs(predict(f,z)-z$I_empirical))<1e-5)
stopifnot(inherits(try(scscale_empirical_fit(z,'umi',d=2000),silent=TRUE),'try-error'))
# Batch A is the coefficient of (B-1), with no hidden n_reference.
b <- c(1,4,8,16,32,64,100)
z <- data.frame(B=b,I_empirical=4-.8*log(1+.012*(b-1)))
f <- scscale_empirical_fit(z,'batch')
stopifnot(max(abs(coef(f)-c(I_B1=4,C=.8,A=.012)))<1e-4)
# Equal-replicate batch fitting must preserve its objective under grouping.
z <- z[rep(seq_len(nrow(z)),seq_len(nrow(z))),]
z$I_empirical <- z$I_empirical+seq(-.01,.01,length.out=nrow(z))
f <- scscale_empirical_fit(z,'batch')
stopifnot(abs(f$metrics$weighted_rss-sum((z$I_empirical-predict(f,z))^2))<1e-12)
# Level-mean R2 and variance weights are independently reconstructed.
z <- data.frame(n=rep(c(100,200,500,1000,3000),each=3))
z$I_empirical <- 3-.5*log(1+200/z$n)+rep(c(-.02,0,.02),5)
f <- scscale_empirical_fit(z,'cell')
a <- aggregate(I_empirical~n,z,mean)
expected <- 1-sum((a$I_empirical-predict(f,a$n))^2)/sum((a$I_empirical-mean(a$I_empirical))^2)
stopifnot(abs(f$metrics$r_squared-expected)<1e-12,f$weighting=='inverse_variance')
# Frozen spike-model outputs are checked separately in tutorial-workflow.R.
cat('Equation, parameter recovery, extrapolation, weighting and API checks passed\n')
