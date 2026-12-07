# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
mu.A = 0.175/12
sig.A = 0.258/sqrt(12)
sig2.A = sig.A^2
mu.B = 0.055/12
sig.B = 0.115/sqrt(12)
sig2.B = sig.B^2
rho.AB = -0.164
sig.AB = rho.AB*sig.A*sig.B
sigma.mat = matrix(c(sig2.A, sig.AB, sig.AB, sig2.B),
                   2, 2, byrow=TRUE) 
mu.vec = c(mu.A, mu.B) 
sd.vec = c(sig.A, sig.B) 
names(mu.vec) = names(sd.vec) = c("asset.A", "asset.B") 
dimnames(sigma.mat) = list(names(mu.vec), names(mu.vec))

# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
x1.A = 0.5 
x1.B = 1 - x1.A 
x1.vec = c(x1.A, x1.B) 
names(x1.vec) = names(mu.vec)
mu.p1 = x1.A*mu.A + x1.B*mu.B 
sig2.p1 = x1.A^2 * sig2.A + x1.B^2 * sig2.B + 2*x1.A*x1.B*sig.AB 
sig.p1 = sqrt(sig2.p1)
cbind(mu.p1, sig2.p1, sig.p1)

# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
library(mvtnorm)
n.obs = 60 
set.seed(125) 
returns.sim = rmvnorm(n.obs, mean=mu.vec, sigma=sigma.mat) 
colnames(returns.sim) = names(mu.vec)
rp1.sim = returns.sim%*%x1.vec

# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
muhat.vals = colMeans(returns.sim) 
sig2hat.vals = apply(returns.sim, 2, var) 
sigmahat.vals = apply(returns.sim, 2, sd) 
covmat.hat = cov(returns.sim) 
covhat = covmat.hat[1,2]
rbind(muhat.vals, sig2hat.vals, sigmahat.vals)

# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
covhat

# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
# estimated standard errors
se.muhat = sigmahat.vals/sqrt(n.obs) 
se.sigmahat = sigmahat.vals/sqrt(2*n.obs) 
rbind(se.muhat, se.sigmahat)

# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
# 95% confidence intervals 
lower.mu = muhat.vals - 2*se.muhat 
upper.mu = muhat.vals + 2*se.muhat 
lower.sigma = sigmahat.vals - 2*se.sigmahat 
upper.sigma = sigmahat.vals + 2*se.sigmahat 
cbind(lower.mu, upper.mu)

# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
cbind(lower.sigma, upper.sigma)

# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
muhat.p1 = mean(rp1.sim) 
sig2hat.p1 = as.numeric(var(rp1.sim)) 
sigmahat.p1 = sd(rp1.sim) 
cbind(muhat.p1, sig2hat.p1, sigmahat.p1)

# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
muhat.p1 = as.numeric(x1.A*muhat.vals[1] + x1.B*muhat.vals[2]) 
sig2hat.p1 = as.numeric(x1.A^2 * sig2hat.vals[1] + 
                        x1.B^2 * sig2hat.vals[2] + 
                        2*x1.A*x1.B*covhat) 
sighat.p1 = sqrt(sig2hat.p1) 
cbind(muhat.p1, sig2hat.p1, sigmahat.p1)

# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
# estimated standard errors
se.muhat.p1 = sigmahat.p1/sqrt(n.obs) 
se.sigmahat.p1 = sigmahat.p1/sqrt(2*n.obs) 
cbind(se.muhat.p1, se.sigmahat.p1)

# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
# 95% confidence intervals 
lower.mu = muhat.p1 - 2*se.muhat.p1 
upper.mu = muhat.p1 + 2*se.muhat.p1 
lower.sigma = sigmahat.p1 - 2*se.sigmahat.p1 
upper.sigma = sigmahat.p1 + 2*se.sigmahat.p1 
ans = rbind(c(lower.mu, upper.mu),             
c(lower.sigma, upper.sigma)) 
colnames(ans) = c("lower", "upper") 
rownames(ans) = c("mu.p", "sigma.p") 
ans

# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
# true values
plot(sd.vec, mu.vec, pch=16, col="black",       
     ylim=c(-0.01, 0.04), xlim=c(0, 0.1),      
     xlab=expression(sigma[p]), ylab=expression(mu[p]),      
     cex=2) 
abline(h=0) 
points(sig.p1, mu.p1, pch=16, col="black", cex=2) 
text(x=sig.A, y=mu.A, labels="A", pos=4, cex = 1.5) 
text(x=sig.B, y=mu.B, labels="B", pos=4, cex = 1.5) 
text(x=sig.p1, y=mu.p1, labels="P", pos=4, cex = 1.5) 
# estimates 
points(sigmahat.vals, muhat.vals, pch=16, col="blue", cex=2) 
points(sigmahat.p1, muhat.p1, pch=16, col="blue", cex=2) 
text(x=sigmahat.vals[1], y=muhat.vals[1], labels="A Hat",       
     col="blue", pos=4, cex = 1.5) 
text(x=sigmahat.vals[2], y=muhat.vals[2], labels="B Hat",       
     col="blue", pos=4, cex = 1.5) 
text(x=sigmahat.p1, y=muhat.p1, labels="P Hat",       
     col="blue", pos=4, cex = 1.5)

# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
library(ellipse)
plot(sd.vec, mu.vec, pch=16, col="black",       
     ylim=c(-0.01, 0.06), xlim=c(0, 0.1),      
     xlab=expression(sigma[p]), ylab=expression(mu[p]),cex=2) 
abline(h=0) 
points(sig.p1, mu.p1, pch=16, col="black", cex=2) 
text(x=sig.A, y=mu.A, labels="A", pos=4, cex = 1.5) 
text(x=sig.B, y=mu.B, labels="B", pos=4, cex = 1.5) 
text(x=sig.p1, y=mu.p1, labels="P", pos=4, cex = 1.5) 
# estimates points(sigmahat.vals, muhat.vals, 
#                  pch=16, col="blue", cex=2)
points(sigmahat.p1, muhat.p1, pch=16, col="blue", cex=2) 
text(x=sigmahat.vals[1], y=muhat.vals[1], labels="A Hat",       
   col="blue", pos=4, cex = 1.5) 
text(x=sigmahat.vals[2], y=muhat.vals[2], labels="B Hat",       
     col="blue", pos=4, cex = 1.5) 
text(x=sigmahat.p1, y=muhat.p1, labels="P Hat",       
     col="blue", pos=4, cex = 1.5)
# Create asymptotic variances 
V.A = matrix(c(se.sigmahat[1]^2, 0 ,0, 
               se.muhat[1]^2), 2, 2, byrow=TRUE) 
V.B = matrix(c(se.sigmahat[2]^2, 0 ,0, 
               se.muhat[2]^2), 2, 2, byrow=TRUE) 
V.P = matrix(c(se.sigmahat.p1^2, 0 ,0, 
               se.muhat.p1^2), 2, 2, byrow=TRUE)
# plot confidence ellipses 

lines(ellipse::ellipse(V.A, center=center1, level=0.95), col="red" , lwd=2) 

lines(ellipse::ellipse(V.A, centre=c(sigmahat.vals[1], 
                            muhat.vals[1]), level=0.95), 
      col="red" , lwd=2) 
lines(ellipse::ellipse(V.B, centre=c(sigmahat.vals[2], 
                            muhat.vals[2]), level=0.95),         
      col="red", lwd=2 ) 
lines(ellipse::ellipse(V.P, centre=c(sigmahat.p1, 
                            muhat.p1), level=0.95),         
      col="red", lwd=2 )

# ---- 15.1 Statistical Analysis of Portfolios: Two Assets
n.boot = 500 
mu.boot = matrix(0, n.boot, 3) 
sd.boot = matrix(0, n.boot, 3) 
colnames(mu.boot) = colnames(sd.boot) = c("A", "B", "P")
set.seed(123) 
for (i in 1:n.boot) {   
   boot.idx = sample(n.obs, replace=TRUE)   
   ret.boot = returns.sim[boot.idx, ]    
   rp1.boot = ret.boot%*%x1.vec   
   ret.boot = cbind(ret.boot, rp1.boot)   
   mu.boot[i, ] = colMeans(ret.boot)   
   sd.boot[i, ] = apply(ret.boot, 2, sd)  
}

# ---- 15.1.1 Estimation error in the portfolio frontier
x.A = seq(from=-0.4, to=1.4, by=0.1) 
x.B = 1 - x.A

# ---- 15.1.1 Estimation error in the portfolio frontier
mu.p = x.A*mu.A + x.B*mu.B 
sig2.p = x.A^2 * sig2.A + x.B^2 * sig2.B + 2*x.A*x.B*sig.AB 
sig.p = sqrt(sig2.p)

# ---- 15.1.1 Estimation error in the portfolio frontier
muhat.p = x.A*muhat.vals["asset.A"] + x.B*muhat.vals["asset.B"] 
sig2hat.p = x.A^2 * sig2hat.vals["asset.A"] + 
   x.B^2 * sig2hat.vals["asset.B"] + 2*x.A*x.B*covhat 
sighat.p = sqrt(sig2hat.p)

# ---- 15.1.1 Estimation error in the portfolio frontier
plot(sig.p, mu.p, pch=16, type="b", col="black",       
     ylim=c(-0.01, 0.041), xlim=c(0, 0.125),      
     xlab=expression(sigma[p]), ylab=expression(mu[p]), cex=1) 
abline(h=0) 
points(sd.vec, mu.vec, pch=16, col="black", cex=2) 
text(x=sig.A, y=mu.A, labels="A", pos=3, cex = 1.5) 
text(x=sig.B, y=mu.B, labels="B", pos=3, cex = 1.5) 
# estimated assets and frontier 
points(sighat.p, muhat.p, type="b", pch=16, col="blue", cex=1) 
points(sigmahat.vals, muhat.vals, pch=16, col="blue", cex=2) 
text(x=sigmahat.vals[1], y=muhat.vals[1], labels="A Hat",       
     col="blue", pos=3, cex = 1.5) 
text(x=sigmahat.vals[2], y=muhat.vals[2], labels="B Hat",       
     col="blue", pos=2, cex = 1.5)

# ---- 15.1.1 Estimation error in the portfolio frontier
# initialize matrices 
n.boot = 1000 
mu.boot = matrix(0, n.boot, length(x.A)) 
sd.boot = matrix(0, n.boot, length(x.A)) 
colnames(mu.boot) = colnames(sd.boot) = 
      paste("P", 1:length(x.A), sep=".") 
# bootstrap loop 
set.seed(123) 
for (i in 1:n.boot) {   
   boot.idx = sample(n.obs, replace=TRUE)   
   ret.boot = returns.sim[boot.idx, ]    
# CER model estimates   
   muhat.boot = colMeans(ret.boot)   
   sig2hat.boot = apply(ret.boot, 2, var)   
   sigmahat.boot = sqrt(sig2hat.boot)   
   covhat.boot = cov(ret.boot)[1,2]   
# portfolio risk return estimates   
   mu.boot[i, ] = x.A*muhat.boot[1] + x.B*muhat.boot[2]   
   sig2.boot = x.A^2 * sig2hat.boot[1] + 
      x.B^2 * sig2hat.boot[2] + 2*x.A*x.B*covhat.boot   
   sd.boot[i, ] = sqrt(sig2.boot) 
}

# ---- 15.1.1 Estimation error in the portfolio frontier
# set up plot area
plot(sig.p, mu.p, type="n", ylim=c(-0.02, 0.07), xlim=c(0, 0.13),      
     xlab=expression(sigma[p]), ylab=expression(mu[p])) 
# plot bootstrap estimates 
for (i in 1:length(x.A)) {   
   points(sd.boot[, i], mu.boot[, i], pch=16, col="lightblue") 
}
# plot true frontier
points(sig.p, mu.p, pch=16, type="b", col="black", cex=1) 
abline(h=0) 
# plot true assets
points(sd.vec, mu.vec, pch=16, col="black", cex=2) 
text(x=sig.A, y=mu.A, labels="A", pos=3, cex = 1.5) 
text(x=sig.B, y=mu.B, labels="B", pos=3, cex = 1.5) 
# plot estimated frontier 
points(sighat.p, muhat.p, type="b", pch=16, col="blue", cex=1) 
# plot estimated assets
points(sigmahat.vals, muhat.vals, pch=16, col="blue", cex=2) 
text(x=sigmahat.vals[1], y=muhat.vals[1], labels="A Hat",       
     col="blue", pos=3, cex = 1.5) 
text(x=sigmahat.vals[2], y=muhat.vals[2], labels="B Hat",       
     col="blue", pos=2, cex = 1.5)

# ---- 15.1.2 Statistical properties of the global minimum variance portfolio
# True global min variance portfolio weights
xA.min = (sig2.B - sig.AB)/(sig2.A + sig2.B - 2*sig.AB) 
xB.min = 1 - xA.min 
c(xA.min, xB.min)

# ---- 15.1.2 Statistical properties of the global minimum variance portfolio
# Estimated min variance portfolio weights
xA.min.hat = (sig2hat.vals[2] - covhat)/
             (sig2hat.vals[1] + sig2hat.vals[2] - 2*covhat) 
xB.min.hat = 1 - xA.min.hat 
c(xA.min.hat, xB.min.hat)

# ---- 15.1.2 Statistical properties of the global minimum variance portfolio
# Expected return and volatility of true global minimum variance portfolio 
mu.p.min = xA.min*mu.A + xB.min*mu.B 
sig2.p.min = xA.min^2 * sig2.A + xB.min^2 * sig2.B + 
               2*xA.min*xB.min*sig.AB 
sig.p.min = sqrt(sig2.p.min) 
c(mu.p.min, sig.p.min)

# ---- 15.1.2 Statistical properties of the global minimum variance portfolio
# Expected return and volatility of estimated global 
# minimum variance portfolio 
mu.p.min.hat = as.numeric(xA.min.hat*muhat.vals[1] + 
                             xB.min.hat*muhat.vals[2]) 
sig2.p.min.hat = xA.min.hat^2 * sig2hat.vals[1] + 
                 xB.min.hat^2 * sig2hat.vals[2] + 
                 2*xA.min.hat*xB.min.hat*covhat 
sig.p.min.hat = as.numeric(sqrt(sig2.p.min.hat)) 
c(mu.p.min.hat, sig.p.min.hat)

# ---- 15.1.2 Statistical properties of the global minimum variance portfolio
# initialize matrices 
n.boot = 1000 
weights.boot = matrix(0, n.boot, 2) 
stats.boot = matrix(0, n.boot, 2) 
colnames(weights.boot) = names(mu.vec)  
colnames(stats.boot) = c("mu", "sigma") 
# bootstrap loop 
set.seed(123) 
for (i in 1:n.boot) {   
   boot.idx = sample(n.obs, replace=TRUE)   
   ret.boot = returns.sim[boot.idx, ]    
# CER model estimates   
   muhat.boot = colMeans(ret.boot)   
   sig2hat.boot = apply(ret.boot, 2, var)   
   sigmahat.boot = sqrt(sig2hat.boot)   
   covhat.boot = cov(ret.boot)[1,2]   
# global minimum variance portfolio weights   
   weights.boot[i, 1] = (sig2hat.boot[2] - covhat.boot)/
                        (sig2hat.boot[1] + sig2hat.boot[2] - 
                            2*covhat.boot)   
   weights.boot[i, 2] = 1 - weights.boot[i, 1]   
# portfolio risk return estimates   
   stats.boot[i, "mu"] = weights.boot[i, 1]*muhat.boot[1] + 
                         weights.boot[i, 2]*muhat.boot[2]   
   sig2.boot = (weights.boot[i, 1]^2 * sig2hat.boot[1] + 
                weights.boot[i, 2]^2 * sig2hat.boot[2]                 
                + 2*weights.boot[i, 1]*weights.boot[i, 2]*covhat.boot)   
   stats.boot[i, "sigma"] = sqrt(sig2.boot) 
}

# ---- 15.1.2 Statistical properties of the global minimum variance portfolio
colMeans(weights.boot) - c(xA.min.hat, xB.min.hat)

# ---- 15.1.2 Statistical properties of the global minimum variance portfolio
cor(weights.boot)[1,2]

# ---- 15.1.2 Statistical properties of the global minimum variance portfolio
apply(weights.boot, 2, sd)

# ---- 15.1.2 Statistical properties of the global minimum variance portfolio
colMeans(stats.boot) - c(mu.p.min.hat, sig.p.min.hat)

# ---- 15.1.2 Statistical properties of the global minimum variance portfolio
apply(stats.boot, 2, sd)

# ---- 15.1.2 Statistical properties of the global minimum variance portfolio
sig.p.min.hat/sqrt(n.obs)

# ---- 15.1.2 Statistical properties of the global minimum variance portfolio
sig.p.min.hat/sqrt(2*n.obs)

# ---- 15.1.3 Statistical properties of the Sharpe ratio and the tangency portfolio
r.f = 0.03/12
SR.true = (mu.vec - r.f)/sd.vec 
SR.true

# ---- 15.1.3 Statistical properties of the Sharpe ratio and the tangency portfolio
SR.hat = (muhat.vals - r.f)/sigmahat.vals 
SR.hat

# ---- 15.1.3 Statistical properties of the Sharpe ratio and the tangency portfolio
n.boot = 500 
mu.boot = matrix(0, n.boot, 2) 
sd.boot = matrix(0, n.boot, 2) 
SR.boot = matrix(0, n.boot, 2) 
colnames(mu.boot) = colnames(sd.boot) = colnames(SR.boot) = c("A", "B")
set.seed(123) 
for (i in 1:n.boot) {   
   boot.idx = sample(n.obs, replace=TRUE)   
   ret.boot = returns.sim[boot.idx, ]    
   mu.boot[i, ] = colMeans(ret.boot)   
   sd.boot[i, ] = apply(ret.boot, 2, sd)    
   SR.boot[i, ] = (mu.boot[i, ] - r.f)/sd.boot[i, ] 
} 
# find index of max and min bootstrap Sharpe ratios
maxSRidx.A = which(SR.boot[, 1] == max(SR.boot[, 1])) 
minSRidx.A = which(SR.boot[, 1] == min(SR.boot[, 1])) 
maxSRidx.B = which(SR.boot[, 2] == max(SR.boot[, 2])) 
minSRidx.B = which(SR.boot[, 2] == min(SR.boot[, 2]))

# ---- 15.1.3 Statistical properties of the Sharpe ratio and the tangency portfolio
apply(SR.boot, 2, max)

# ---- 15.1.3 Statistical properties of the Sharpe ratio and the tangency portfolio
apply(SR.boot, 2, min)

# ---- 15.1.3 Statistical properties of the Sharpe ratio and the tangency portfolio
# bias
biasSR.boot = colMeans(SR.boot) - c(SR.true) 
biasSR.boot

# ---- 15.1.3 Statistical properties of the Sharpe ratio and the tangency portfolio
# bias relative to true values
biasSR.boot/SR.true

# ---- 15.1.3 Statistical properties of the Sharpe ratio and the tangency portfolio
SR.hat.biasAdjust = SR.hat - biasSR.boot 
SR.hat.biasAdjust

# ---- 15.1.3 Statistical properties of the Sharpe ratio and the tangency portfolio
SR.true

# ---- 15.1.3 Statistical properties of the Sharpe ratio and the tangency portfolio
apply(SR.boot, 2, sd)

# ---- 15.1.3 Statistical properties of the Sharpe ratio and the tangency portfolio
# 95% CI for SR.A
quantile(SR.boot[, 1], probs=c(0.025, 0.975))

# ---- 15.1.3 Statistical properties of the Sharpe ratio and the tangency portfolio
# 95% CI for SR.B
quantile(SR.boot[, 2], probs=c(0.025, 0.975))
