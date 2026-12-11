suppressPackageStartupMessages(library(scScale))
b<-rep(c(1,4,8,16,32,64,100),each=3)
z<-data.frame(B=b,I_empirical=4-.8*log1p(120*(b-1)/10000))
f<-scscale_empirical_fit(z,'batch',n_reference=10000,n_starts=24)
stopifnot(inherits(f,'scscale_empirical_fit'),max(abs(predict(f,z)-z$I_empirical))<1e-4,
 identical(as.numeric(predict(f,1)),unname(coef(f)['I_B1'])),f$metrics$r_squared>.999999)
stopifnot(inherits(try(scscale_empirical_fit(z,'batch',n_reference=10000,weighting='inverse_variance'),silent=TRUE),'try-error'))
stopifnot(inherits(try(predict(f,0),silent=TRUE),'try-error'))
z$I_empirical[1]<-NA
stopifnot(inherits(try(scscale_empirical_fit(z,'batch',n_reference=10000),silent=TRUE),'try-error'))
cat('Batch API recovery and invalid-input checks passed\n')
z<-data.frame(B=c(0,1,4,8),I_empirical=c(4,4,3,2))
stopifnot(inherits(try(scscale_empirical_fit(z,'batch',n_reference=10000),silent=TRUE),'try-error'))
