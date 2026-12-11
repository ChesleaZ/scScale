# Rebuild only the bundled empirical fits from existing information scores.
# Usage: Rscript update_empirical.R /path/to/scScale
library(scScale)
p <- normalizePath(commandArgs(TRUE)[1])
load(file.path(p,'data','combat_s1.rda'))
before <- combat_s1
for(axis in c('cell','umi')) {
  z <- combat_s1$scaling$observations
  z <- z[z$axis==axis,]
  f <- if(axis=='umi') scscale_empirical_fit(z,axis,level_col='rho',seed=20261209) else scscale_empirical_fit(z,axis)
  combat_s1$scaling$empirical[[axis]] <- f
  i <- combat_s1$scaling$curves$axis==axis & combat_s1$scaling$curves$model=='Empirical'
  combat_s1$scaling$curves$predicted[i] <- predict(f,combat_s1$scaling$curves$x[i])
  pts <- combat_s1$scaling$points
  pts <- pts[pts$axis==axis,]
  pred <- predict(f,pts$x)
  i <- combat_s1$scaling$scores$axis==axis & combat_s1$scaling$scores$model=='Empirical'
  combat_s1$scaling$scores$R2[i] <- 1-sum((pts$mean-pred)^2)/sum((pts$mean-mean(pts$mean))^2)
  combat_s1$scaling$scores$RMSE[i] <- sqrt(mean((pts$mean-pred)^2))
}
# Nothing affecting S1 or the spike curves is changed.
stopifnot(identical(before[names(before)!='scaling'],combat_s1[names(combat_s1)!='scaling']))
for(n in setdiff(names(before$scaling),c('empirical','curves','scores')))
 stopifnot(identical(before$scaling[[n]],combat_s1$scaling[[n]]))
i <- before$scaling$curves$model=='Spike'
stopifnot(identical(before$scaling$curves[i,],combat_s1$scaling$curves[i,]))
save(combat_s1,file=file.path(p,'data','combat_s1.rda'),compress='xz')
cat('Updated empirical references; all S1 inputs and spike predictions unchanged.\n')
