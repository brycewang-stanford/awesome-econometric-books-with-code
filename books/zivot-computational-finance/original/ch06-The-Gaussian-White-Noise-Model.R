# ---- 6.2 Monte Carlo Simulation of the GWN Model
data(msftDailyPrices) 
msftPrices = to.monthly(msftDailyPrices, OHLC=FALSE) 
smpl = "1998-01::2012-05" 
msftPrices = msftPrices[smpl] 
msftRetC = na.omit(Return.calculate(msftPrices, method="log"))
mu.msftRetC = mean(msftRetC)
sigma.msftRetC = sd(msftRetC)
c(mu.msftRetC, sigma.msftRetC)

# ---- 6.2 Monte Carlo Simulation of the GWN Model
mu = 0.004
sd.e = 0.10
n.obs = length(msftRetC)
set.seed(111)
sim.e = rnorm(n.obs, mean=0, sd=sd.e)
sim.ret = mu + sim.e
sim.ret = xts(sim.ret, index(msftRetC))

# ---- 6.2 Monte Carlo Simulation of the GWN Model
p0 = 2.58
sim.p = p0 + mu*seq(n.obs) + cumsum(sim.e)
sim.p = c(p0, sim.p)
sim.P = exp(sim.p)
sim.p = xts(sim.p, index(msftPrices)) 
sim.P = xts(sim.P, index(msftPrices))

# ---- 6.2 Monte Carlo Simulation of the GWN Model
sim.e = matrix(0, n.obs, 10)
set.seed(111)
for (i in 1:10) {
sim.e[,i] = rnorm(n.obs, mean=0, sd=sd.e)
}
sim.ret = mu + sim.e
sim.ret = xts(sim.ret, index(msftRetC))
colnames(sim.ret) = paste("sim", 1:10, sep=".")

# ---- 6.2.1 Simulating returns on more than one asset
data(sp500DailyPrices, sbuxDailyPrices) 
sp500Prices = to.monthly(sp500DailyPrices, OHLC=FALSE) 
sbuxPrices = to.monthly(sbuxDailyPrices, OHLC=FALSE) 
sp500Prices = sp500Prices[smpl] 
sbuxPrices = sbuxPrices[smpl] 
sp500RetC = na.omit(Return.calculate(sp500Prices, method="log"))
sbuxRetC = na.omit(Return.calculate(sbuxPrices, method="log"))
gwnRetC = merge(msftRetC, sbuxRetC, sp500RetC) 
colnames(gwnRetC) = c("MSFT", "SBUX", "SP500")

# ---- 6.2.1 Simulating returns on more than one asset
mean.vals = apply(gwnRetC, 2, mean)
sd.vals = apply(gwnRetC, 2, sd)
rbind(mean.vals, sd.vals)

# ---- 6.2.1 Simulating returns on more than one asset
cov(gwnRetC)

# ---- 6.2.1 Simulating returns on more than one asset
cor(gwnRetC)

# ---- 6.2.1 Simulating returns on more than one asset
muVec = apply(gwnRetC, 2, mean)
covMat = cov(gwnRetC)

# ---- 6.2.1 Simulating returns on more than one asset
set.seed(123)
e.sim = rmvnorm(n.obs, sigma=covMat)
returns.sim = muVec + t(e.sim)
returns.sim = t(returns.sim)
colnames(returns.sim) = colnames(gwnRetC)
returns.sim = xts(returns.sim, index(gwnRetC))

# ---- 6.2.1 Simulating returns on more than one asset
mean.vals = apply(returns.sim, 2, mean)
sd.vals = apply(returns.sim, 2, sd)
rbind(mean.vals, sd.vals)

# ---- 6.2.1 Simulating returns on more than one asset
cov(returns.sim)

# ---- 6.2.1 Simulating returns on more than one asset
cor(returns.sim)

# ---- 6.5 Problems: The GWN Return Mode
suppressPackageStartupMessages(library(IntroCompFinR))
suppressPackageStartupMessages(library(corrplot))
suppressPackageStartupMessages(library(PerformanceAnalytics))
suppressPackageStartupMessages(library(xts))
options(digits = 3)
Sys.setenv(TZ="UTC")

# ---- 6.5 Problems: The GWN Return Mode
data(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = merge(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = to.monthly(fiveStocks, OHLC=FALSE)

# ---- 6.5 Problems: The GWN Return Mode
fiveStocksRet = na.omit(Return.calculate(fiveStocks, method = "log"))
head(fiveStocksRet, n=3)

# ---- 6.6 Solutions to Selected Problems
library(IntroCompFinR)
library(corrplot)
library(PerformanceAnalytics)
library(xts)
options(digits = 3)
Sys.setenv(TZ="UTC")

# ---- 6.6 Solutions to Selected Problems
data(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = merge(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = to.monthly(fiveStocks, OHLC=FALSE)

# ---- 6.6 Solutions to Selected Problems
head(fiveStocks, n=3)

# ---- 6.6 Solutions to Selected Problems
tail(fiveStocks, n=3)

# ---- 6.6 Solutions to Selected Problems
fiveStocksRet = na.omit(Return.calculate(fiveStocks, method = "log"))
head(fiveStocksRet, n=3)

# ---- 6.6 Solutions to Selected Problems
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

# ---- 6.6 Solutions to Selected Problems
cbind(muhat.vals,sigma2hat.vals,sigmahat.vals)

# ---- 6.6 Solutions to Selected Problems
plot(sigmahat.vals, muhat.vals,  ylim=c(0, 0.03), xlim=c(0, 0.20), ylab=expression(mu[p]),
     xlab=expression(sigma[p]), pch=16, col="blue", cex=2, cex.lab=1.5)     
text(sigmahat.vals, muhat.vals, labels=colnames(fiveStocksRet), pos=4, cex = 1.5)

# ---- 6.6 Solutions to Selected Problems
rbind(covhat.vals, rhohat.vals)

# ---- 6.6 Solutions to Selected Problems
corrplot.mixed(cor.mat, lower="number", upper="ellipse")

# ---- 6.6 Solutions to Selected Problems
nobs = nrow(fiveStocksRet)
se.muhat = sigmahat.vals/sqrt(nobs)
se.sigma2hat = sigma2hat.vals/sqrt(nobs/2)
se.sigmahat = sigmahat.vals/sqrt(2*nobs)
se.rhohat = (1-rhohat.vals^2)/sqrt(nobs)

# ---- 6.6 Solutions to Selected Problems
cbind(muhat.vals, se.muhat)

# ---- 6.6 Solutions to Selected Problems
cbind(sigma2hat.vals, se.sigma2hat, sigmahat.vals, se.sigmahat)

# ---- 6.6 Solutions to Selected Problems
cbind(rhohat.vals,se.rhohat)

# ---- 6.6 Solutions to Selected Problems
mu.lower.95 = muhat.vals - 2*se.muhat
mu.upper.95 = muhat.vals + 2*se.muhat
mu.lower.99 = muhat.vals - 3*se.muhat
mu.upper.99 = muhat.vals + 3*se.muhat
cbind(mu.lower.95,mu.upper.95, mu.lower.99,mu.upper.99)

# ---- 6.6 Solutions to Selected Problems
sigma2.lower.95 = sigma2hat.vals - 2*se.sigma2hat
sigma2.upper.95 = sigma2hat.vals + 2*se.sigma2hat
sigma2.lower.99 = sigma2hat.vals - 3*se.sigma2hat
sigma2.upper.99 = sigma2hat.vals + 3*se.sigma2hat
cbind(sigma2.lower.95,sigma2.upper.95,sigma2.lower.99,sigma2.upper.99)

# ---- 6.6 Solutions to Selected Problems
sigma.lower.95 = sigmahat.vals - 2*se.sigmahat
sigma.upper.95 = sigmahat.vals + 2*se.sigmahat
sigma.lower.99 = sigmahat.vals - 3*se.sigmahat
sigma.upper.99 = sigmahat.vals + 3*se.sigmahat
cbind(sigma.lower.95,sigma.upper.95,sigma.lower.99,sigma.upper.99)

# ---- 6.6 Solutions to Selected Problems
rho.lower.95 = rhohat.vals - 2*se.rhohat
rho.upper.95 = rhohat.vals + 2*se.rhohat
rho.lower.99 = rhohat.vals - 3*se.rhohat
rho.upper.99 = rhohat.vals + 3*se.rhohat
cbind(rho.lower.95,rho.upper.95,rho.lower.99,rho.upper.99)

# ---- 6.6 Solutions to Selected Problems
Value.at.Risk = function(x,p=0.05,w=100000) {
  x = as.matrix(x)
  q = apply(x, 2, mean) + apply(x, 2, sd)*qnorm(p)
  VaR = (exp(q) - 1)*w
  VaR
}

# ---- 6.6 Solutions to Selected Problems
Value.at.Risk(fiveStocksRet,p=0.05,w=100000)

# ---- 6.6 Solutions to Selected Problems
Value.at.Risk(fiveStocksRet,p=0.01,w=100000)

# ---- 6.6 Solutions to Selected Problems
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

# ---- 6.6 Solutions to Selected Problems
par(mfrow=c(2,2))
hist(sim.means,xlab="mu hat", col="slateblue1")
abline(v=mu, col="white", lwd=2)
hist(sim.vars,xlab="sigma2 hat", col="slateblue1")
abline(v=sigma^2, col="white", lwd=2)
hist(sim.sds,xlab="sigma hat", col="slateblue1")
abline(v=sigma, col="white", lwd=2)
par(mfrow=c(1,1))

# ---- 6.6 Solutions to Selected Problems
c(mu, mean(sim.means))

# ---- 6.6 Solutions to Selected Problems
mean(sim.means) - mu

# ---- 6.6 Solutions to Selected Problems
c(sigma^2, mean(sim.vars))

# ---- 6.6 Solutions to Selected Problems
mean(sim.vars) - sigma^2

# ---- 6.6 Solutions to Selected Problems
c(sigma, mean(sim.sds))

# ---- 6.6 Solutions to Selected Problems
mean(sim.sds) - sigma

# ---- 6.6 Solutions to Selected Problems
c(se.muhat["AMZN"], sd(sim.means))

# ---- 6.6 Solutions to Selected Problems
c(se.sigma2hat["AMZN"], sd(sim.vars))

# ---- 6.6 Solutions to Selected Problems
c(se.sigmahat["AMZN"], sd(sim.sds))
