# ---- 7.4 Estimators for the Parameters of the GWN Model
data(msftDailyPrices, sp500DailyPrices, sbuxDailyPrices) 
msftPrices = to.monthly(msftDailyPrices, OHLC=FALSE) 
sp500Prices = to.monthly(sp500DailyPrices, OHLC=FALSE) 
sbuxPrices = to.monthly(sbuxDailyPrices, OHLC=FALSE) 
# set sample to match examples in other chapters
smpl = "1998-01::2012-05" 
msftPrices = msftPrices[smpl] 
sp500Prices = sp500Prices[smpl] 
sbuxPrices = sbuxPrices[smpl] 
# calculate returns 
msftRetS = na.omit(Return.calculate(msftPrices, method="simple"))
sp500RetS = na.omit(Return.calculate(sp500Prices, method="simple"))
sbuxRetS = na.omit(Return.calculate(sbuxPrices, method="simple"))
msftRetC = log(1 + msftRetS) 
sp500RetC = log(1 + sp500RetS) 
sbuxRetC = log(1 + sbuxRetS) 
# merged data set 
gwnRetS = merge(msftRetS, sbuxRetS, sp500RetS) 
gwnRetC = merge(msftRetC, sbuxRetC, sp500RetC) 
colnames(gwnRetS) = colnames(gwnRetC) = c("MSFT", "SBUX", "SP500")

# ---- 7.4 Estimators for the Parameters of the GWN Model
muhat = apply(gwnRetC,2,mean)
muhat

# ---- 7.4 Estimators for the Parameters of the GWN Model
sigma2hat = apply(gwnRetC,2,var)
sigmahat = apply(gwnRetC,2,sd)
rbind(sigma2hat, sigmahat)

# ---- 7.4 Estimators for the Parameters of the GWN Model
covmat = var(gwnRetC)
covmat

# ---- 7.4 Estimators for the Parameters of the GWN Model
cormat = cor(gwnRetC)
cormat

# ---- 7.4 Estimators for the Parameters of the GWN Model
covhat = covmat[lower.tri(covmat)]
rhohat = cormat[lower.tri(cormat)]
names(covhat) <- names(rhohat) <- 
c("msft,sbux","msft,sp500","sbux,sp500")
covhat

# ---- 7.4 Estimators for the Parameters of the GWN Model
rhohat

# ---- 7.5.2 Precision
n.obs = nrow(gwnRetC)
seMuhat = sigmahat/sqrt(n.obs)

# ---- 7.5.2 Precision
cbind(muhat, seMuhat)

# ---- 7.5.2 Precision
muhat/seMuhat

# ---- 7.5.2 Precision
seSigma2hat = sigma2hat/sqrt(n.obs/2)
seSigmahat = sigmahat/sqrt(2*n.obs)
cbind(sigma2hat, seSigma2hat, sigmahat, seSigmahat)

# ---- 7.5.2 Precision
seCovhat = sqrt(sigma2hat[c("MSFT","MSFT","SBUX")]*sigma2hat[c("SBUX","SP500","SP500")]*(1 + rhohat^2))/sqrt(n.obs)
seRhohat = (1-rhohat^2)/sqrt(n.obs)
cbind(covhat, seCovhat, rhohat, seRhohat)

# ---- 7.5.3.2 Confidence Intervals for \(\mu_{i}\)
t.975 = qt(0.975, df=(n.obs-1))
t.975

# ---- 7.5.3.2 Confidence Intervals for \(\mu_{i}\)
lower = muhat - t.975*seMuhat
upper = muhat + t.975*seMuhat
width = upper - lower
ans= cbind(lower, upper, width)
colnames(ans) = c("2.5%", "97.5%", "Width")
ans

# ---- 7.5.3.4 Approximate Confidence Intervals for \(\sigma_{i}^{2},\sigma_{i}\), \(\sigma_{ij}\), and \(\rho_{ij}\)
# 95% confidence interval for variance
lowerSigma2 = sigma2hat - 2*seSigma2hat
upperSigma2 = sigma2hat + 2*seSigma2hat
widthSigma2 = upperSigma2 - lowerSigma2
ans = cbind(lowerSigma2, upperSigma2, widthSigma2)
colnames(ans) = c("2.5%", "97.5%", "Width")
ans

# ---- 7.5.3.4 Approximate Confidence Intervals for \(\sigma_{i}^{2},\sigma_{i}\), \(\sigma_{ij}\), and \(\rho_{ij}\)
# 95% confidence interval for volatility
lowerSigma = sigmahat - 2*seSigmahat
upperSigma = sigmahat + 2*seSigmahat
widthSigma = upperSigma - lowerSigma
ans = cbind(lowerSigma, upperSigma, widthSigma)
colnames(ans) = c("2.5%", "97.5%", "Width")
ans

# ---- 7.5.3.4 Approximate Confidence Intervals for \(\sigma_{i}^{2},\sigma_{i}\), \(\sigma_{ij}\), and \(\rho_{ij}\)
lowerCov = covhat - 2*seCovhat
upperCov = covhat + 2*seCovhat
widthCov = upperCov - lowerCov
ans = cbind(lowerCov, upperCov, widthCov)
colnames(ans) = c("2.5%", "97.5%", "Width")
ans

# ---- 7.5.3.4 Approximate Confidence Intervals for \(\sigma_{i}^{2},\sigma_{i}\), \(\sigma_{ij}\), and \(\rho_{ij}\)
lowerRho = rhohat - 2*seRhohat
upperRho = rhohat + 2*seRhohat
widthRho = upperRho - lowerRho
ans = cbind(lowerRho, upperRho, widthRho)
colnames(ans) = c("2.5%", "97.5%", "Width")
ans

# ---- 7.6.1 Evaluating the Statistical Properties of \(\hat{\mu}\) Using Monte Carlo Simulation
mu = 0.05
sigma = 0.10
n.obs = 100
n.sim = 1000
set.seed(111)
sim.means = rep(0,n.sim)
mu.lower = rep(0,n.sim)
mu.upper = rep(0,n.sim)
qt.975 = qt(0.975, n.obs-1)
for (sim in 1:n.sim) {
    sim.ret = rnorm(n.obs,mean=mu,sd=sigma)
    sim.means[sim] = mean(sim.ret)
    se.muhat = sd(sim.ret)/sqrt(n.obs)
    mu.lower[sim] = sim.means[sim]-qt.975*se.muhat
    mu.upper[sim] = sim.means[sim]+qt.975*se.muhat
}

# ---- 7.6.1 Evaluating the Statistical Properties of \(\hat{\mu}\) Using Monte Carlo Simulation
ans = c(mean(sim.means), sd(sim.means))
names(ans) = c("Mu", "Sigma")
ans

# ---- 7.6.1 Evaluating the Statistical Properties of \(\hat{\mu}\) Using Monte Carlo Simulation
in.interval = mu >= mu.lower & mu <= mu.upper
sum(in.interval)/n.sim

# ---- 7.6.2 Evaluating the Statistical Properties of \(\hat{\sigma}_{i}^{2}\) and \(\hat{\sigma}_{i}\) Using Monte Carlo simulation
mu = 0.05
sigma = 0.10
n.obs = 100
n.sim = 1000
set.seed(111)
sim.sigma2 = rep(0,n.sim)
sigma2.lower = rep(0,n.sim)
sigma2.upper = rep(0,n.sim)
sim.sigma = rep(0,n.sim)
sigma.lower = rep(0,n.sim)
sigma.upper = rep(0,n.sim)
for (sim in 1:n.sim) {
    sim.ret = rnorm(n.obs,mean=mu,sd=sigma)
    sim.sigma2[sim] = var(sim.ret)
    sim.sigma[sim] = sqrt(sim.sigma2[sim])
    sigma2.lower[sim] = sim.sigma2[sim] - 2*sim.sigma2[sim]/sqrt(n.obs/2)
    sigma2.upper[sim] = sim.sigma2[sim] + 2*sim.sigma2[sim]/sqrt(n.obs/2)
    sigma.lower[sim] = sim.sigma[sim] - 2*sim.sigma[sim]/sqrt(n.obs*2)
    sigma.upper[sim] = sim.sigma[sim] + 2*sim.sigma[sim]/sqrt(n.obs*2)
}

# ---- 7.6.2 Evaluating the Statistical Properties of \(\hat{\sigma}_{i}^{2}\) and \(\hat{\sigma}_{i}\) Using Monte Carlo simulation
ans = rbind(c(sigma^2,mean(sim.sigma2),mean(sim.sigma2) - sigma^2),
            c(sigma, mean(sim.sigma), mean(sim.sigma) - sigma))
colnames(ans) = c("True Value", "Mean", "Bias")
rownames(ans) = c("Variance", "Volatility")
round(ans, digits=5)

# ---- 7.6.2 Evaluating the Statistical Properties of \(\hat{\sigma}_{i}^{2}\) and \(\hat{\sigma}_{i}\) Using Monte Carlo simulation
ans = rbind(c(sd(sim.sigma2),sigma^2/sqrt(n.obs/2)),
            c(sd(sim.sigma), sigma/sqrt(2*n.obs)))
colnames(ans) = c("MC Std Error", "Analytic Std Error")
rownames(ans) = c("Variance", "Volatility")
ans

# ---- 7.6.2 Evaluating the Statistical Properties of \(\hat{\sigma}_{i}^{2}\) and \(\hat{\sigma}_{i}\) Using Monte Carlo simulation
in.interval.sigma2 = sigma^2 >= sigma2.lower & sigma^2 <= sigma2.upper
in.interval.sigma = sigma >= sigma.lower & sigma <= sigma.upper
ans = rbind(c(sum(in.interval.sigma2)/n.sim,0.95),
            c(sum(in.interval.sigma)/n.sim,0.95))
colnames(ans) = c("MC Coverage", "True Coverage")
rownames(ans) = c("Variance", "Volatility")
ans

# ---- 7.6.3 Evaluating the Statistical Properties of \(\hat{\sigma}_{ij}\) and \(\hat{\rho}_{ij}\) by Monte Carlo simulation
library(mvtnorm)
n.obs = 100
n.sim = 1000
set.seed(111)
sim.corrs = rep(0, n.sim)   # initialize vectors
sim.covs = rep(0, n.sim)
muvec = c(0.05, 0.03)
sigmavec = c(0.1, 0.05)
names(muvec) = names(sigmavec) = c("Asset.1", "Asset.2")
rho12 = 0.75
cov12 = rho12*sigmavec[1]*sigmavec[2]
Sigma = diag(sigmavec^2)
Sigma[1,2] = Sigma[2,1] = cov12
rho.lower = rep(0,n.sim)  
rho.upper = rep(0,n.sim)
cov.lower = rep(0,n.sim)
cov.upper = rep(0,n.sim)
for (sim in 1:n.sim) {
    sim.ret = rmvnorm(n.obs,mean=muvec, sigma=Sigma)
    sim.corrs[sim] = cor(sim.ret)[1,2]
    sim.covs[sim] = cov(sim.ret)[1,2]
    sig1hat2 = cov(sim.ret)[1,1]
    sig2hat2 = cov(sim.ret)[2,2]
    se.rhohat = (1 - sim.corrs[sim]^2)/sqrt(n.obs)
    se.covhat = sqrt((sig1hat2*sig2hat2)*(1+sim.corrs[sim]^2))/sqrt(n.obs)
    rho.lower[sim] = sim.corrs[sim] - 2*se.rhohat
    rho.upper[sim] = sim.corrs[sim] + 2*se.rhohat
    cov.lower[sim] = sim.covs[sim] - 2*se.covhat
    cov.upper[sim] = sim.covs[sim] + 2*se.covhat
}

# ---- 7.6.3 Evaluating the Statistical Properties of \(\hat{\sigma}_{ij}\) and \(\hat{\rho}_{ij}\) by Monte Carlo simulation
secovhat.a = sqrt((sigmavec[1]^2*sigmavec[2]^2)*(1+rho12^2))/sqrt(n.obs)
serhohat.a = (1 - rho12^2)/sqrt(n.obs)
ans = rbind(c(cov12, mean(sim.covs),sd(sim.covs),secovhat.a),
            c(rho12, mean(sim.corrs), sd(sim.corrs), serhohat.a))
colnames(ans) = c("True Value", "MC Mean", "MC SE", "Analytic SE")
rownames(ans) = c("Covariance", "Correlation")
ans

# ---- 7.6.3 Evaluating the Statistical Properties of \(\hat{\sigma}_{ij}\) and \(\hat{\rho}_{ij}\) by Monte Carlo simulation
in.interval.rho = (rho12 >= rho.lower) & (rho12 <= rho.upper)
in.interval.cov = (cov12 >= cov.lower) & (cov12 <= cov.upper)
ans = rbind(c(sum(in.interval.cov)/n.sim,0.95),
            c(sum(in.interval.rho)/n.sim,0.95))
colnames(ans) = c("MC Coverage", "True Coverage")
rownames(ans) = c("Covariance", "Correlation")
ans

# ---- 7.9 Problems: Estimation of The GWN Model
library(IntroCompFinR)
library(corrplot)
library(PerformanceAnalytics)
library(xts)
options(digits = 3)
Sys.setenv(TZ="UTC")

# ---- 7.9 Problems: Estimation of The GWN Model
data(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = merge(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = to.monthly(fiveStocks, OHLC=FALSE)

# ---- 7.9 Problems: Estimation of The GWN Model
head(fiveStocks, n=3)

# ---- 7.9 Problems: Estimation of The GWN Model
tail(fiveStocks, n=3)

# ---- 7.9 Problems: Estimation of The GWN Model
fiveStocksRet = na.omit(Return.calculate(fiveStocks, method = "log"))
head(fiveStocksRet, n=3)

# ---- 7.10 Solutions to Selected Problems
library(IntroCompFinR)
library(corrplot)
library(PerformanceAnalytics)
library(xts)
options(digits = 3)
Sys.setenv(TZ="UTC")

# ---- 7.10 Solutions to Selected Problems
data(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = merge(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = to.monthly(fiveStocks, OHLC=FALSE)

# ---- 7.10 Solutions to Selected Problems
head(fiveStocks, n=3)

# ---- 7.10 Solutions to Selected Problems
tail(fiveStocks, n=3)

# ---- 7.10 Solutions to Selected Problems
fiveStocksRet = na.omit(Return.calculate(fiveStocks, method = "log"))
head(fiveStocksRet, n=3)

# ---- 7.10 Solutions to Selected Problems
muhat.vals = apply(fiveStocksRet, 2, mean)
sigma2hat.vals = apply(fiveStocksRet, 2, var)
sigmahat.vals = apply(fiveStocksRet, 2, sd)
cov.mat = var(fiveStocksRet)
cor.mat = cor(fiveStocksRet)
covhat.vals = cov.mat[lower.tri(cov.mat)]
rhohat.vals = cor.mat[lower.tri(cor.mat)]
names(covhat.vals) <- names(rhohat.vals) <- 
  c("AMZN,BA","AMZN,COST","AMZN,JWN", "AMZN,SBUX",
    "BA,COST", "BA,JWN", "BA,SBUX",
    "COST, JWN", "COST,SBUX",
    "JWN, SBUX")

# ---- 7.10 Solutions to Selected Problems
cbind(muhat.vals,sigma2hat.vals,sigmahat.vals)

# ---- 7.10 Solutions to Selected Problems
plot(sigmahat.vals, muhat.vals,  ylim=c(0, 0.03), xlim=c(0, 0.20), ylab=expression(mu[p]),
     xlab=expression(sigma[p]), pch=16, col="blue", cex=2, cex.lab=1.5)     
text(sigmahat.vals, muhat.vals, labels=colnames(fiveStocksRet), pos=4, cex = 1.5)

# ---- 7.10 Solutions to Selected Problems
rbind(covhat.vals, rhohat.vals)

# ---- 7.10 Solutions to Selected Problems
corrplot.mixed(cor.mat, lower="number", upper="ellipse")

# ---- 7.10 Solutions to Selected Problems
nobs = nrow(fiveStocksRet)
se.muhat = sigmahat.vals/sqrt(nobs)
se.sigma2hat = sigma2hat.vals/sqrt(nobs/2)
se.sigmahat = sigmahat.vals/sqrt(2*nobs)
se.rhohat = (1-rhohat.vals^2)/sqrt(nobs)

# ---- 7.10 Solutions to Selected Problems
cbind(muhat.vals, se.muhat)

# ---- 7.10 Solutions to Selected Problems
cbind(sigma2hat.vals, se.sigma2hat, sigmahat.vals, se.sigmahat)

# ---- 7.10 Solutions to Selected Problems
cbind(rhohat.vals,se.rhohat)

# ---- 7.10 Solutions to Selected Problems
mu.lower.95 = muhat.vals - 2*se.muhat
mu.upper.95 = muhat.vals + 2*se.muhat
mu.lower.99 = muhat.vals - 3*se.muhat
mu.upper.99 = muhat.vals + 3*se.muhat
cbind(mu.lower.95,mu.upper.95, mu.lower.99,mu.upper.99)

# ---- 7.10 Solutions to Selected Problems
sigma2.lower.95 = sigma2hat.vals - 2*se.sigma2hat
sigma2.upper.95 = sigma2hat.vals + 2*se.sigma2hat
sigma2.lower.99 = sigma2hat.vals - 3*se.sigma2hat
sigma2.upper.99 = sigma2hat.vals + 3*se.sigma2hat
cbind(sigma2.lower.95,sigma2.upper.95,sigma2.lower.99,sigma2.upper.99)

# ---- 7.10 Solutions to Selected Problems
sigma.lower.95 = sigmahat.vals - 2*se.sigmahat
sigma.upper.95 = sigmahat.vals + 2*se.sigmahat
sigma.lower.99 = sigmahat.vals - 3*se.sigmahat
sigma.upper.99 = sigmahat.vals + 3*se.sigmahat
cbind(sigma.lower.95,sigma.upper.95,sigma.lower.99,sigma.upper.99)

# ---- 7.10 Solutions to Selected Problems
rho.lower.95 = rhohat.vals - 2*se.rhohat
rho.upper.95 = rhohat.vals + 2*se.rhohat
rho.lower.99 = rhohat.vals - 3*se.rhohat
rho.upper.99 = rhohat.vals + 3*se.rhohat
cbind(rho.lower.95,rho.upper.95,rho.lower.99,rho.upper.99)

# ---- 7.10 Solutions to Selected Problems
Value.at.Risk = function(x,p=0.05,w=100000) {
  x = as.matrix(x)
  q = apply(x, 2, mean) + apply(x, 2, sd)*qnorm(p)
  VaR = (exp(q) - 1)*w
  VaR
}

# ---- 7.10 Solutions to Selected Problems
Value.at.Risk(fiveStocksRet,p=0.05,w=100000)

# ---- 7.10 Solutions to Selected Problems
Value.at.Risk(fiveStocksRet,p=0.01,w=100000)

# ---- 7.10 Solutions to Selected Problems
mu = 0.0204
sigma = 0.168
n.obs = 203
set.seed(123)
n.sim = 1000

sim.means = rep(0,n.sim)
sim.vars = rep(0,n.sim)
sim.sds = rep(0,n.sim)
for (sim in 1:n.sim) {
  sim.ret = rnorm(n.obs,mean=mu,sd=sigma)
  sim.means[sim] = mean(sim.ret)
  sim.vars[sim] = var(sim.ret)
  sim.sds[sim] = sqrt(sim.vars[sim])
}

# ---- 7.10 Solutions to Selected Problems
par(mfrow=c(2,2))
hist(sim.means,xlab="mu hat", col="slateblue1")
abline(v=mu, col="white", lwd=2)
hist(sim.vars,xlab="sigma2 hat", col="slateblue1")
abline(v=sigma^2, col="white", lwd=2)
hist(sim.sds,xlab="sigma hat", col="slateblue1")
abline(v=sigma, col="white", lwd=2)
par(mfrow=c(1,1))

# ---- 7.10 Solutions to Selected Problems
c(mu, mean(sim.means))

# ---- 7.10 Solutions to Selected Problems
mean(sim.means) - mu

# ---- 7.10 Solutions to Selected Problems
c(sigma^2, mean(sim.vars))

# ---- 7.10 Solutions to Selected Problems
mean(sim.vars) - sigma^2

# ---- 7.10 Solutions to Selected Problems
c(sigma, mean(sim.sds))

# ---- 7.10 Solutions to Selected Problems
mean(sim.sds) - sigma

# ---- 7.10 Solutions to Selected Problems
c(se.muhat["AMZN"], sd(sim.means))

# ---- 7.10 Solutions to Selected Problems
c(se.sigma2hat["AMZN"], sd(sim.vars))

# ---- 7.10 Solutions to Selected Problems
c(se.sigmahat["AMZN"], sd(sim.sds))
