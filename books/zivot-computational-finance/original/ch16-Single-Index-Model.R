# ---- 16.1 Motivation
# get data from IntroCompFin package
data(baDailyPrices, jwnDailyPrices, 
     msftDailyPrices, sbuxDailyPrices, sp500DailyPrices) 
baPrices = to.monthly(baDailyPrices, OHLC=FALSE) 
jwnPrices = to.monthly(jwnDailyPrices, OHLC=FALSE) 
msftPrices = to.monthly(msftDailyPrices, OHLC=FALSE) 
sbuxPrices = to.monthly(sbuxDailyPrices, OHLC=FALSE) 
sp500Prices = to.monthly(sp500DailyPrices, OHLC=FALSE) 
siPrices = merge(baPrices, jwnPrices, msftPrices, 
                 sbuxPrices, sp500Prices)

# ---- 16.1 Motivation
smpl = "1998-01::2012-05" 
siPrices = siPrices[smpl] 
siRetS = na.omit(Return.calculate(siPrices, method="simple")) 
head(siRetS, n=3)

# ---- 16.1 Motivation
plot.zoo(siPrices, main="", lwd=2, col="blue")

# ---- 16.1 Motivation
par(mfrow=c(2,2))
plot.zoo(siRetS[,c("SP500","BA")], plot.type="single", 
         main="S&P 500 and Boeing", ylab="returns", 
         col=c("blue","orange"), lwd=c(2,2)) 
abline(h=0)
plot.zoo(siRetS[,c("SP500","JWN")], plot.type="single", 
         main="S&P 500 and Nordstom", ylab="returns", 
         col=c("blue","orange"), lwd=c(2,2)) 
abline(h=0)
plot.zoo(siRetS[,c("SP500","MSFT")], plot.type="single", 
         main="S&P 500 and Microsoft", ylab="returns", 
         col=c("blue","orange"), lwd=c(2,2)) 
abline(h=0)
plot.zoo(siRetS[,c("SP500","SBUX")], plot.type="single", 
         main="S&P 500 and Starbucks", ylab="returns", 
         col=c("blue","orange"), lwd=c(2,2)) 
abline(h=0)

# ---- 16.1 Motivation
par(mfrow=c(1,1))

# ---- 16.1 Motivation
covmatHat = cov(siRetS)
covmatHat

# ---- 16.1 Motivation
cormatHat = cov2cor(covmatHat)
cormatHat

# ---- 16.1 Motivation
corrplot.mixed(cormatHat, upper="ellipse")

# ---- 16.1 Motivation
siRetSmat = coredata(siRetS) 
par(mfrow=c(2,2)) 
plot(siRetSmat[, "SP500"], siRetSmat[, "BA"], 
     main="S&P 500 and Boeing", col="cornflowerblue",
     lwd=2, pch=16, cex=2, xlab="S&P 500", 
     ylab="BA", ylim=c(-0.4, 0.4)) 
abline(h=0,v=0)
plot(siRetSmat[, "SP500"], siRetSmat[, "JWN"], 
     main="S&P 500 and Nordstrom", col="cornflowerblue",
     lwd=2, pch=16, cex=2, xlab="S&P 500", 
     ylab="JWN", ylim=c(-0.4, 0.4)) 
abline(h=0,v=0)
plot(siRetSmat[, "SP500"], siRetSmat[, "MSFT"], 
     main="S&P 500 and Microsoft", col="cornflowerblue",
     lwd=2, pch=16, cex=2, xlab="S&P 500", 
     ylab="MSFT", ylim=c(-0.4, 0.4)) 
abline(h=0,v=0)
plot(siRetSmat[, "SP500"], siRetSmat[, "SBUX"], 
     main="S&P 500 and Starbucks", col="cornflowerblue",
     lwd=2, pch=16, cex=2, xlab="S&P 500", 
     ylab="SBUX", ylim=c(-0.4, 0.4)) 
abline(h=0,v=0)

# ---- 16.3 Monte Carlo Simulation of the SI Model
alpha.BA = 0.005 
beta.BA = 0.98 
sd.e.BA = 0.08 
mu.sp500 = 0.003 
sd.sp500 = 0.048

# ---- 16.3 Monte Carlo Simulation of the SI Model
n.sim = nrow(siRetS) 
set.seed(123) 
sp500.sim = rnorm(n.sim, mu.sp500, sd.sp500) 
e.BA.sim = rnorm(n.sim, 0, sd.e.BA) 
BA.sim = alpha.BA + beta.BA*sp500.sim + e.BA.sim 
BA.sim = xts(BA.sim, index(siRetS)) 
sp500.sim = xts(sp500.sim, index(siRetS)) 
colnames(BA.sim) = "BA.sim" 
colnames(sp500.sim) = "SP500.sim"

# ---- 16.4.1 Plug-in principle estimates
assetNames = colnames(siRetS)[1:4] 
muhat = colMeans(siRetS) 
sig2hat = diag(covmatHat)
covAssetsSp500 = covmatHat[assetNames, "SP500"]

# ---- 16.4.1 Plug-in principle estimates
betaHat = covAssetsSp500/sig2hat["SP500"]
betaHat

# ---- 16.4.1 Plug-in principle estimates
alphaHat = muhat[assetNames] - betaHat*muhat["SP500"] 
alphaHat

# ---- 16.4.1 Plug-in principle estimates
sig2eHat = rep(0, length(assetNames)) 
names(sig2eHat) = assetNames 
for (aName in assetNames) {   
     eHat = siRetS[, aName] - alphaHat[aName] - betaHat[aName]*siRetS[, "SP500"]   
     sig2eHat[aName] = crossprod(eHat)/(length(eHat) - 2) 
} 
sig2eHat

# ---- 16.4.1 Plug-in principle estimates
R2 = 1 - sig2eHat/sig2hat[assetNames] 
R2
