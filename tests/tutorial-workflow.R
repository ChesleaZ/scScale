library(scScale)
expected <- c('scscale_fit','scscale_spike_calibrate','scscale_empirical_fit','scscale_cell_scaling','scscale_umi_scaling')
stopifnot(setequal(getNamespaceExports('scScale'),expected))
data(combat_s1)
sf <- combat_s1$scaling$spike_fit
# Predictive parity is tested against frozen curves from the approved tutorial.
for(axis in c('cell','umi')) {
 z <- subset(combat_s1$scaling$curves,model=='Spike' & axis==axis)
 z <- combat_s1$scaling$curves[combat_s1$scaling$curves$model=='Spike' & combat_s1$scaling$curves$axis==axis,]
 observed <- if(axis=='cell')scscale_cell_scaling(sf,n=z$x)$I_theory else scscale_umi_scaling(sf,U=z$x)$I_theory
 stopifnot(max(abs(observed-z$predicted))<1e-12)
}
# Nonzero affine intercept must contribute to predicted information.
f <- structure(list(reference=list(n=100,p_X=20,p_Y=10,median_umi_per_cell_X=30),
 x=list(parameters=data.frame(q_intercept_a=1,q_slope_b=.2)),
 y=list(parameters=data.frame(q_ref=2,theta_ref=.7)),
 alignment=list(P=matrix(.5,1,1))),class='scscale_spike_fit')
actual <- scscale_umi_scaling(f,sampling_rate=.5)$I_theory
q <- 4; theta <- (q*q-.2)/(q*(q+1))
stopifnot(abs(actual-(-.5*log1p(-theta*.7*.25)))<1e-12)
# Spectral fitting still supports matrices as well as the tutorial's spectra.
set.seed(17)
x <- matrix(rnorm(80*120),80,120)
a <- scscale_fit(x,input='normalized',mp_grid_n=500,mp_max_iter=20)
b <- scscale_fit(x,input='representation',mp_grid_n=500,mp_max_iter=20)
stopifnot(is.finite(a$bulk$tau2),is.finite(b$bulk$tau2))
