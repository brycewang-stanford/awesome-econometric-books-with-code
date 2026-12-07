# ---- 9.2.3 Data for hypothesis testing examples
data(msftDailyPrices, sbuxDailyPrices, sp500DailyPrices) 
gwnDailyPrices = merge(msftDailyPrices, sbuxDailyPrices, sp500DailyPrices)
gwnMonthlyPrices = to.monthly(gwnDailyPrices, OHLC=FALSE)

# ---- 9.2.3 Data for hypothesis testing examples
smpl = "1998-01::2012-05" 
gwnMonthlyPrices = gwnMonthlyPrices[smpl] 
gwnMonthlyRetC = na.omit(Return.calculate(gwnMonthlyPrices, method="log"))

# ---- 9.2.3 Data for hypothesis testing examples
plot(gwnMonthlyRetC, multi.panel=TRUE, main="",
     col="blue", lwd=2, yaxis.same=TRUE,
     major.ticks="years", grid.ticks.on="years")

# ---- 9.3.1.1 Two-sided test
set.seed(123)
n.obs = 60
mu = 0.05
sigma = 0.10
ret.sim = mu + rnorm(n.obs, sd = sigma)

# ---- 9.3.1.1 Two-sided test
muhat = mean(ret.sim)
se.muhat = sigma/sqrt(n.obs)
c(muhat, se.muhat)

# ---- 9.3.1.1 Two-sided test
z.score.05 = (muhat - 0.05)/se.muhat
S = abs(z.score.05)
S

# ---- 9.3.1.1 Two-sided test
p.value = 2*(1 - pnorm(S))
p.value

# ---- 9.3.1.1 Two-sided test
z.score.06 = (muhat - 0.06)/se.muhat
S = abs(z.score.06)
S

# ---- 9.3.1.1 Two-sided test
p.value = 2*(1 - pnorm(S))
p.value

# ---- 9.3.1.1 Two-sided test
z.score.10 = (muhat - 0.10)/se.muhat
S = abs(z.score.10)
S

# ---- 9.3.1.1 Two-sided test
p.value = 2*(1 - pnorm(S))
p.value

# ---- 9.3.1.2 One-sided test
z.score.05 = (muhat - 0.05)/se.muhat
p.value.05 = 1 - pnorm(z.score.05)
z.score.06 = (muhat - 0.06)/se.muhat
p.value.06 = 1 - pnorm(z.score.06)
z.score.10 = (muhat - 0.10)/se.muhat
p.value.10 = 1 - pnorm(z.score.10)
ans = rbind(c(z.score.05, p.value.05),
            c(z.score.06, p.value.06),
            c(z.score.10, p.value.10))
colnames(ans) = c("Z-score", "P-value")
rownames(ans) = c("H0:mu=0.05", "H0:mu=0.06","H0:mu=0.10")
ans

# ---- 9.3.2 Exact tests with \(\sigma\) unknown
qt(0.975, df=59)

# ---- 9.3.2 Exact tests with \(\sigma\) unknown
sigmahat = sd(ret.sim)
sehat.muhat = sigmahat/sqrt(n.obs)
c(sehat.muhat, se.muhat)

# ---- 9.3.2 Exact tests with \(\sigma\) unknown
t.ratio.05 = (muhat - 0.05)/sehat.muhat
t.ratio.06 = (muhat - 0.06)/sehat.muhat
t.ratio.10 = (muhat - 0.10)/sehat.muhat
S.05 = abs(t.ratio.05)
S.06 = abs(t.ratio.06)
S.10 = abs(t.ratio.10)
ans = c(S.05, S.06, S.10)
names(ans) = c("S.05", "S.06", "S.07")
ans

# ---- 9.3.2 Exact tests with \(\sigma\) unknown
S.vals = c(S.05, S.06, S.10)
p.values = 2*(1 - pt(S.vals, df=59))
p.values

# ---- 9.3.3 Z-scores under asymptotic normality of estimators
n.obs = nrow(gwnMonthlyRetC) 
muhat.vals = apply(gwnMonthlyRetC, 2, mean) 
muhat.vals

# ---- 9.3.3 Z-scores under asymptotic normality of estimators
sigmahat.vals = apply(gwnMonthlyRetC, 2, sd) 
se.muhat = sigmahat.vals/sqrt(n.obs) 
se.muhat

# ---- 9.3.3 Z-scores under asymptotic normality of estimators
z.scores = muhat.vals/se.muhat 
S.vals = abs(z.scores)
S.vals

# ---- 9.3.3 Z-scores under asymptotic normality of estimators
2*(1-pnorm(S.vals))

# ---- 9.3.3 Z-scores under asymptotic normality of estimators
corhat.mat = cor(gwnMonthlyRetC) 
rhohat.vals = corhat.mat[lower.tri(corhat.mat)] 
names(rhohat.vals) = c("MSFT.SBUX", "MSFT.SP500", "SBUX.SP500") 
rhohat.vals

# ---- 9.3.3 Z-scores under asymptotic normality of estimators
se.rhohat = (1 - rhohat.vals^2)/sqrt(n.obs) 
se.rhohat

# ---- 9.3.3 Z-scores under asymptotic normality of estimators
z.scores = (rhohat.vals - 0.5)/se.rhohat 
S.vals = abs(z.scores)
S.vals

# ---- 9.3.3 Z-scores under asymptotic normality of estimators
2*(1-pnorm(S.vals))

# ---- 9.3.4 Relationship between hypothesis tests and confidence intervals
lower = muhat.vals - 2*se.muhat 
upper = muhat.vals + 2*se.muhat 
cbind(lower, upper)

# ---- 9.3.4 Relationship between hypothesis tests and confidence intervals
lower = rhohat.vals - 2*se.rhohat 
upper = rhohat.vals + 2*se.rhohat 
cbind(lower, upper)

# ---- 9.4.1 Test for equal means between two assets
delta.hat = muhat.vals["MSFT"] - muhat.vals["SBUX"]
sig2hat.vals = sigmahat.vals^2
covhat = cov(gwnMonthlyRetC[, c("MSFT", "SBUX")])[1,2]
sehat.deltahat = sqrt((sig2hat.vals["MSFT"]+sig2hat.vals["SBUX"]-2*covhat)/n.obs)
z.score.delta = delta.hat/sehat.deltahat
S= abs(z.score.delta)
ans = c(delta.hat, sehat.deltahat, S)
names(ans) = c("Estimate", "Std Error", "Test Statistic")
ans

# ---- 9.4.2 Test for equal Sharpe ratios between two assets
r.f = 0.03/12
SR.msft = (muhat.vals["MSFT"]-r.f)/sigmahat.vals["MSFT"]
SR.sbux = (muhat.vals["SBUX"]-r.f)/sigmahat.vals["SBUX"]
corhat = cor(gwnMonthlyRetC[, c("MSFT", "SBUX")])[1,2]
delta.hat = SR.msft - SR.sbux
var.deltahat = (2 + 0.5*(SR.msft^2 + SR.sbux^2)
                -2*corhat*(1+0.5*SR.msft*SR.sbux))
se.deltahat = sqrt(var.deltahat)
z.score.delta = delta.hat/se.deltahat
S = abs(z.score.delta)
ans = c(SR.msft, SR.sbux, delta.hat, se.deltahat, S)
names(ans) = c("SR.msft", "S.sbux", "deltahat", "se.deltahat", "S")
ans

# ---- 9.6.1.1 JB test based on skewness and kurtosis
qchisq(c(0.90, 0.95, 0.99), 2)

# ---- 9.6.1.1 JB test based on skewness and kurtosis
skewhat = skewness(gwnMonthlyRetC) 
ekurthat = kurtosis(gwnMonthlyRetC) 
rbind(skewhat, ekurthat)

# ---- 9.6.1.1 JB test based on skewness and kurtosis
n.obs = nrow(gwnMonthlyRetC) 
JB = n.obs*((as.numeric(skewhat)^2)/6 + (as.numeric(ekurthat)^2)/24) 
names(JB) = colnames(gwnMonthlyRetC) 
JB

# ---- 9.6.1.1 JB test based on skewness and kurtosis
jarque.bera.test(gwnMonthlyRetC[, 1])

# ---- 9.6.1.1 JB test based on skewness and kurtosis
jarque.bera.test(gwnMonthlyRetC[, 2])

# ---- 9.6.1.1 JB test based on skewness and kurtosis
jarque.bera.test(gwnMonthlyRetC[, 3])

# ---- 9.6.4 Tests for constant parameters based on rolling estimators
roll.muhat = rollapply(gwnMonthlyRetC, width = 24, by = 1, 
                       by.column = TRUE, FUN = mean, align = "right")
roll.sigmahat = rollapply(gwnMonthlyRetC, width = 24, by = 1, 
                          by.column = TRUE, FUN = sd, align = "right")

# ---- 9.6.4 Tests for constant parameters based on rolling estimators
se.muhat.SBUX = roll.sigmahat[, "SBUX"]/sqrt(24)
se.sigmahat.SBUX = roll.sigmahat[, "SBUX"]/sqrt(2 * 24)
lower.muhat.SBUX = roll.muhat[, "SBUX"] - 2 * se.muhat.SBUX
upper.muhat.SBUX = roll.muhat[, "SBUX"] + 2 * se.muhat.SBUX
lower.sigmahat.SBUX = roll.sigmahat[, "SBUX"] - 2 * se.sigmahat.SBUX
upper.sigmahat.SBUX = roll.sigmahat[, "SBUX"] + 2 * se.sigmahat.SBUX
# plot estimates with standard error bands
dataToPlot = merge(roll.muhat[, "SBUX"], lower.muhat.SBUX, 
                   upper.muhat.SBUX, roll.sigmahat[,"SBUX"],
                   lower.sigmahat.SBUX, upper.sigmahat.SBUX)
my.panel <- function(...) {
  lines(...)
  abline(h = 0)
}
plot.zoo(dataToPlot, main = "", screens = c(1, 1, 1, 2, 2, 2),
         lwd = 2, col = c("black","red", "red", "black", "red", "red"),
         lty = c("solid", "dashed", "dashed", "solid", "dashed", "dashed"),
         panel = my.panel, ylab = list("muhat", "sigmahat"))

# ---- 9.10 Problems: Hypothesis Testing in the GWN Model
suppressPackageStartupMessages(library(IntroCompFinR))
suppressPackageStartupMessages(library(corrplot))
suppressPackageStartupMessages(library(PerformanceAnalytics))
suppressPackageStartupMessages(library(xts))
options(digits = 3)
Sys.setenv(TZ="UTC")

# ---- 9.10 Problems: Hypothesis Testing in the GWN Model
data(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = merge(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = to.monthly(fiveStocks, OHLC=FALSE)

# ---- 9.10 Problems: Hypothesis Testing in the GWN Model
fiveStocksRet = na.omit(Return.calculate(fiveStocks, method = "log"))
head(fiveStocksRet, n=3)

# ---- 9.11 Solutions to Selected Problems
suppressPackageStartupMessages(library(IntroCompFinR))
suppressPackageStartupMessages(library(PerformanceAnalytics))
suppressPackageStartupMessages(library(xts))
suppressPackageStartupMessages(library(boot))
options(digits = 3)
Sys.setenv(TZ="UTC")

# ---- 9.11 Solutions to Selected Problems
data(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = merge(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = to.monthly(fiveStocks, OHLC=FALSE)

# ---- 9.11 Solutions to Selected Problems
fiveStocksRet = na.omit(Return.calculate(fiveStocks, method = "log"))
head(fiveStocksRet, n=3)

# ---- 9.11 Solutions to Selected Problems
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

# ---- 9.11 Solutions to Selected Problems
cbind(muhat.vals,sigma2hat.vals,sigmahat.vals)

# ---- 9.11 Solutions to Selected Problems
rbind(covhat.vals, rhohat.vals)

# ---- 9.11 Solutions to Selected Problems
nobs = nrow(fiveStocksRet)
se.muhat = sigmahat.vals/sqrt(nobs)
se.sigma2hat = sigma2hat.vals/sqrt(nobs/2)
se.sigmahat = sigmahat.vals/sqrt(2*nobs)
se.rhohat = (1-rhohat.vals^2)/sqrt(nobs)

# ---- 9.11 Solutions to Selected Problems
cbind(muhat.vals, se.muhat)

# ---- 9.11 Solutions to Selected Problems
cbind(sigma2hat.vals, se.sigma2hat, sigmahat.vals, se.sigmahat)

# ---- 9.11 Solutions to Selected Problems
cbind(rhohat.vals,se.rhohat)

# ---- 9.11 Solutions to Selected Problems
B = 1000
muhat.boot = matrix(0, B, ncol(fiveStocksRet))
sigma2hat.boot = matrix(0, B, ncol(fiveStocksRet))
sigmahat.boot = matrix(0, B, ncol(fiveStocksRet))
rhohat.boot = matrix(0, B, length(rhohat.vals))
colnames(muhat.boot) = colnames(fiveStocksRet)
colnames(sigma2hat.boot) = colnames(fiveStocksRet)
colnames(sigmahat.boot) = colnames(fiveStocksRet)
colnames(rhohat.boot) = names(rhohat.vals)
n.obs = nrow(fiveStocksRet)
set.seed(123)
for (i in 1:B) {
  idx = sample(1:n.obs, replace=TRUE)
  boot.data = coredata(fiveStocksRet)[idx, ]
  muhat.boot[i, ] = apply(boot.data, 2, mean)
  sigma2hat.boot[i, ] = apply(boot.data, 2, var)
  sigmahat.boot[i, ] = apply(boot.data, 2, sd)
  cor.mat = cor(boot.data)
  rhohat.boot[i, ] = cor.mat[lower.tri(cor.mat)]
}

# ---- 9.11 Solutions to Selected Problems
se.muhat.boot = apply(muhat.boot, 2, sd)
se.sigma2hat.boot = apply(sigma2hat.boot, 2, sd)
se.sigmahat.boot = apply(sigmahat.boot, 2, sd)
se.rhohat.boot = apply(rhohat.boot, 2, sd)

# ---- 9.11 Solutions to Selected Problems
cbind(se.muhat, se.muhat.boot)

# ---- 9.11 Solutions to Selected Problems
cbind(se.sigma2hat, se.sigma2hat.boot)

# ---- 9.11 Solutions to Selected Problems
cbind(se.sigmahat, se.sigmahat.boot)

# ---- 9.11 Solutions to Selected Problems
par(mfrow=c(3,2))
hist(muhat.boot[, 1], main=colnames(muhat.boot)[1], col="cornflowerblue")
hist(muhat.boot[, 2], main=colnames(muhat.boot)[2], col="cornflowerblue")
hist(muhat.boot[, 3], main=colnames(muhat.boot)[3], col="cornflowerblue")
hist(muhat.boot[, 4], main=colnames(muhat.boot)[4], col="cornflowerblue")
hist(muhat.boot[, 5], main=colnames(muhat.boot)[5], col="cornflowerblue")
par(mfrow=c(1,1))

# ---- 9.11 Solutions to Selected Problems
par(mfrow=c(3,2))
qqnorm(muhat.boot[, 1], main=colnames(muhat.boot)[1], col="cornflowerblue")
qqline(muhat.boot[, 1])
qqnorm(muhat.boot[, 2], main=colnames(muhat.boot)[2], col="cornflowerblue")
qqline(muhat.boot[, 2])
qqnorm(muhat.boot[, 3], main=colnames(muhat.boot)[3], col="cornflowerblue")
qqline(muhat.boot[, 3])
qqnorm(muhat.boot[, 4], main=colnames(muhat.boot)[4], col="cornflowerblue")
qqline(muhat.boot[, 4])
qqnorm(muhat.boot[, 5], main=colnames(muhat.boot)[5], col="cornflowerblue")
qqline(muhat.boot[, 5])
par(mfrow=c(1,1))

# ---- 9.11 Solutions to Selected Problems
par(mfrow=c(3,2))
hist(sigma2hat.boot[, 1], main=colnames(sigma2hat.boot)[1], col="cornflowerblue")
hist(sigma2hat.boot[, 2], main=colnames(sigma2hat.boot)[2], col="cornflowerblue")
hist(sigma2hat.boot[, 3], main=colnames(sigma2hat.boot)[3], col="cornflowerblue")
hist(sigma2hat.boot[, 4], main=colnames(sigma2hat.boot)[4], col="cornflowerblue")
hist(sigma2hat.boot[, 5], main=colnames(sigma2hat.boot)[5], col="cornflowerblue")
par(mfrow=c(1,1))

# ---- 9.11 Solutions to Selected Problems
par(mfrow=c(3,2))
qqnorm(sigma2hat.boot[, 1], main=colnames(sigma2hat.boot)[1], col="cornflowerblue")
qqline(sigma2hat.boot[, 1])
qqnorm(sigma2hat.boot[, 2], main=colnames(sigma2hat.boot)[2], col="cornflowerblue")
qqline(sigma2hat.boot[, 2])
qqnorm(sigma2hat.boot[, 3], main=colnames(sigma2hat.boot)[3], col="cornflowerblue")
qqline(sigma2hat.boot[, 3])
qqnorm(sigma2hat.boot[, 4], main=colnames(sigma2hat.boot)[4], col="cornflowerblue")
qqline(sigma2hat.boot[, 4])
qqnorm(sigma2hat.boot[, 5], main=colnames(sigma2hat.boot)[5], col="cornflowerblue")
qqline(sigma2hat.boot[, 5])
par(mfrow=c(1,1))

# ---- 9.11 Solutions to Selected Problems
par(mfrow=c(3,2))
hist(sigmahat.boot[, 1], main=colnames(sigmahat.boot)[1], col="cornflowerblue")
hist(sigmahat.boot[, 2], main=colnames(sigmahat.boot)[2], col="cornflowerblue")
hist(sigmahat.boot[, 3], main=colnames(sigmahat.boot)[3], col="cornflowerblue")
hist(sigmahat.boot[, 4], main=colnames(sigmahat.boot)[4], col="cornflowerblue")
hist(sigmahat.boot[, 5], main=colnames(sigmahat.boot)[5], col="cornflowerblue")
par(mfrow=c(1,1))

# ---- 9.11 Solutions to Selected Problems
par(mfrow=c(3,2))
qqnorm(sigmahat.boot[, 1], main=colnames(sigmahat.boot)[1], col="cornflowerblue")
qqline(sigmahat.boot[, 1])
qqnorm(sigmahat.boot[, 2], main=colnames(sigmahat.boot)[2], col="cornflowerblue")
qqline(sigmahat.boot[, 2])
qqnorm(sigmahat.boot[, 3], main=colnames(sigmahat.boot)[3], col="cornflowerblue")
qqline(sigmahat.boot[, 3])
qqnorm(sigmahat.boot[, 4], main=colnames(sigmahat.boot)[4], col="cornflowerblue")
qqline(sigmahat.boot[, 4])
qqnorm(sigmahat.boot[, 5], main=colnames(sigmahat.boot)[5], col="cornflowerblue")
qqline(sigmahat.boot[, 5])
par(mfrow=c(1,1))

# ---- 9.11 Solutions to Selected Problems
par(mfrow=c(3,2))
hist(rhohat.boot[, 1], main=colnames(rhohat.boot)[1], col="cornflowerblue", xlab="")
hist(rhohat.boot[, 2], main=colnames(rhohat.boot)[2], col="cornflowerblue")
hist(rhohat.boot[, 3], main=colnames(rhohat.boot)[3], col="cornflowerblue")
hist(rhohat.boot[, 4], main=colnames(rhohat.boot)[4], col="cornflowerblue")
hist(rhohat.boot[, 5], main=colnames(rhohat.boot)[5], col="cornflowerblue")
par(mfrow=c(1,1))

# ---- 9.11 Solutions to Selected Problems
par(mfrow=c(3,2))
hist(rhohat.boot[, 6], main=colnames(rhohat.boot)[6], col="cornflowerblue")
hist(rhohat.boot[, 7], main=colnames(rhohat.boot)[7], col="cornflowerblue")
hist(rhohat.boot[, 8], main=colnames(rhohat.boot)[8], col="cornflowerblue")
hist(rhohat.boot[, 9], main=colnames(rhohat.boot)[9], col="cornflowerblue")
hist(rhohat.boot[, 10], main=colnames(rhohat.boot)[10], col="cornflowerblue")
par(mfrow=c(1,1))

# ---- 9.11 Solutions to Selected Problems
par(mfrow=c(3,2))
qqnorm(rhohat.boot[, 1], main=colnames(rhohat.boot)[1], col="cornflowerblue")
qqline(rhohat.boot[, 1])
qqnorm(rhohat.boot[, 2], main=colnames(rhohat.boot)[2], col="cornflowerblue")
qqline(rhohat.boot[, 2])
qqnorm(rhohat.boot[, 3], main=colnames(rhohat.boot)[3], col="cornflowerblue")
qqline(rhohat.boot[, 3])
qqnorm(rhohat.boot[, 4], main=colnames(rhohat.boot)[4], col="cornflowerblue")
qqline(rhohat.boot[, 4])
qqnorm(rhohat.boot[, 5], main=colnames(rhohat.boot)[5], col="cornflowerblue")
qqline(rhohat.boot[, 5])
par(mfrow=c(1,1))

# ---- 9.11 Solutions to Selected Problems
par(mfrow=c(3,2))
qqnorm(rhohat.boot[, 6], main=colnames(rhohat.boot)[6], col="cornflowerblue")
qqline(rhohat.boot[, 6])
qqnorm(rhohat.boot[, 7], main=colnames(rhohat.boot)[7], col="cornflowerblue")
qqline(rhohat.boot[, 7])
qqnorm(rhohat.boot[, 8], main=colnames(rhohat.boot)[8], col="cornflowerblue")
qqline(rhohat.boot[, 8])
qqnorm(rhohat.boot[, 9], main=colnames(rhohat.boot)[9], col="cornflowerblue")
qqline(rhohat.boot[, 9])
qqnorm(rhohat.boot[, 10], main=colnames(rhohat.boot)[10], col="cornflowerblue")
qqline(rhohat.boot[, 10])
par(mfrow=c(1,1))

# ---- 9.11 Solutions to Selected Problems
# 5% Value-at-Risk
ValueAtRisk.boot = function(x, idx, p=0.05, w=100000) {
# x.mat data to be resampled
# idx       vector of scrambled indices created by boot() function
# p     probability value for VaR calculation
# w     value of initial investment
# value:
# ans       Value-at-Risk computed using resampled data

    q = mean(x[idx]) + sd(x[idx])*qnorm(p)
    VaR = (exp(q) - 1)*w
    VaR
}

# ---- 9.11 Solutions to Selected Problems
AMZN.VaR.boot = boot(coredata(fiveStocksRet)[, "AMZN"], statistic = ValueAtRisk.boot, R=999)
AMZN.VaR.boot

# ---- 9.11 Solutions to Selected Problems
boot.ci(AMZN.VaR.boot, conf=0.95, type=c("norm", "perc"))

# ---- 9.11 Solutions to Selected Problems
BA.VaR.boot = boot(coredata(fiveStocksRet)[, "BA"], statistic = ValueAtRisk.boot, R=999)
BA.VaR.boot

# ---- 9.11 Solutions to Selected Problems
boot.ci(BA.VaR.boot, conf=0.95, type=c("norm", "perc"))

# ---- 9.11 Solutions to Selected Problems
COST.VaR.boot = boot(coredata(fiveStocksRet)[, "COST"], statistic = ValueAtRisk.boot, R=999)
COST.VaR.boot

# ---- 9.11 Solutions to Selected Problems
boot.ci(COST.VaR.boot, conf=0.95, type=c("norm", "perc"))

# ---- 9.11 Solutions to Selected Problems
JWN.VaR.boot = boot(coredata(fiveStocksRet)[, "JWN"], statistic = ValueAtRisk.boot, R=999)
JWN.VaR.boot

# ---- 9.11 Solutions to Selected Problems
boot.ci(JWN.VaR.boot, conf=0.95, type=c("norm", "perc"))

# ---- 9.11 Solutions to Selected Problems
SBUX.VaR.boot = boot(coredata(fiveStocksRet)[, "SBUX"], statistic = ValueAtRisk.boot, R=999)
SBUX.VaR.boot

# ---- 9.11 Solutions to Selected Problems
boot.ci(SBUX.VaR.boot, conf=0.95, type=c("norm", "perc"))
