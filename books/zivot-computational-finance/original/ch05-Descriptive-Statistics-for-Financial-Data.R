# ---- 5 Descriptive Statistics for Financial Data
suppressPackageStartupMessages(library(corrplot))
suppressPackageStartupMessages(library(IntroCompFinR))
suppressPackageStartupMessages(library(methods))
suppressPackageStartupMessages(library(PerformanceAnalytics))
suppressPackageStartupMessages(library(sn))
suppressPackageStartupMessages(library(xts))
options(digits=3)

# ---- 5.1.1 Example data
data(msftDailyPrices, sp500DailyPrices)

# ---- 5.1.1 Example data
smpl = "1998-01::2012-05" 
msftDailyPrices = msftDailyPrices[smpl] 
sp500DailyPrices = sp500DailyPrices[smpl]

# ---- 5.1.1 Example data
msftMonthlyPrices = to.monthly(msftDailyPrices, OHLC=FALSE) 
sp500MonthlyPrices = to.monthly(sp500DailyPrices, OHLC=FALSE)

# ---- 5.1.1 Example data
msftSp500DailyPrices = merge(msftDailyPrices, sp500DailyPrices) 
msftSp500MonthlyPrices = merge(msftMonthlyPrices, sp500MonthlyPrices)

# ---- 5.1.1 Example data
msftMonthlyRetS = na.omit(Return.calculate(msftMonthlyPrices, 
                                           method="simple")) 
msftDailyRetS = na.omit(Return.calculate(msftDailyPrices, 
                                         method="simple")) 
sp500MonthlyRetS = na.omit(Return.calculate(sp500MonthlyPrices, 
                                            method="simple")) 
sp500DailyRetS = na.omit(Return.calculate(sp500DailyPrices, 
                                          method="simple")) 
msftSp500MonthlyRetS = na.omit(Return.calculate(msftSp500MonthlyPrices, 
                                                method="simple")) 
msftSp500DailyRetS = na.omit(Return.calculate(msftSp500DailyPrices, 
                                              method="simple"))

# ---- 5.1.1 Example data
msftMonthlyRetC = log(1 + msftMonthlyRetS) 
sp500MonthlyRetC = log(1 + sp500MonthlyRetS) 
msftSp500MonthlyRetC = merge(msftMonthlyRetC, sp500MonthlyRetC)

# ---- 5.1.2 Time plots
plot(msftSp500MonthlyRetS, multi.panel=TRUE, yaxis.same=FALSE, 
     main="", lwd=2, col="blue")

# ---- 5.1.2 Time plots
plot(msftSp500MonthlyRetS, main="", multi.panel=FALSE, lwd=2, 
     col=c("red", "blue"), lty=c("dashed", "solid"), 
     legend.loc = "topright")

# ---- 5.1.2 Time plots
retDiff = msftMonthlyRetS - msftMonthlyRetC
dataToPlot = merge(msftMonthlyRetS, msftMonthlyRetC, retDiff)
colnames(dataToPlot) = c("Simple", "cc", "Diff")
plot(dataToPlot, multi.panel=TRUE, yaxis.same=FALSE, main="", 
         lwd=2, col=c("black", "blue", "red"))

# ---- 5.1.2 Time plots
plot(msftSp500DailyRetS, multi.panel=TRUE, yaxis.same=FALSE,
     main="", col="blue")

# ---- 5.1.3.1 Histograms
par(mfrow=c(2,2))
hist(msftMonthlyRetS, main="", col="cornflowerblue")
hist(msftDailyRetS, main="", col="cornflowerblue")
hist(sp500MonthlyRetS, main="", col="cornflowerblue")
hist(sp500DailyRetS, main="", col="cornflowerblue")

# ---- 5.1.3.1 Histograms
msftHist = hist(msftMonthlyRetS, plot=FALSE, breaks=15)
par(mfrow=c(2,2))
hist(msftMonthlyRetS, main="", col="cornflowerblue")
hist(msftDailyRetS, main="", col="cornflowerblue",
     breaks=msftHist$breaks)
hist(sp500MonthlyRetS, main="", col="cornflowerblue", 
     breaks=msftHist$breaks)
hist(sp500DailyRetS, main="", col="cornflowerblue",
     breaks=msftHist$breaks)

# ---- 5.1.3.1 Histograms
set.seed(123)
gwnDaily = rnorm(length(msftDailyRetS), 
                 mean=mean(msftDailyRetS), sd=sd(msftDailyRetS))
gwnDaily = xts(gwnDaily, index(msftDailyRetS))
gwnMonthly = rnorm(length(msftMonthlyRetS), 
                   mean=mean(msftMonthlyRetS), sd=sd(msftMonthlyRetS))
gwnMonthly = xts(gwnMonthly, index(msftMonthlyRetS))

# ---- 5.1.3.1 Histograms
par(mfrow=c(2,2))
plot.zoo(msftMonthlyRetS, main="Monthly Returns on MSFT",
         lwd=2, col="blue", ylim=c(-0.4, 0.4), ylab="Returns")
abline(h=0)
plot.zoo(gwnMonthly, main="Simulated Normal Returns",
         lwd=2, col="blue", ylim=c(-0.4, 0.4), ylab="Returns")
abline(h=0)
hist(msftMonthlyRetS, main="", col="cornflowerblue", 
     xlab="returns")
hist(gwnMonthly, main="", col="cornflowerblue", 
     xlab="returns", breaks=msftHist$breaks)

# ---- 5.1.3.1 Histograms
msftDailyHist = hist(msftDailyRetS, plot=FALSE, breaks=15)
par(mfrow=c(2,2))
plot.zoo(msftDailyRetS, main="Monthly Returns on MSFT", 
     lwd=2, col="blue", ylim=c(-0.15, 0.15), ylab="Returns")
abline(h=0)
plot.zoo(gwnDaily, main="Simulated Normal Returns",  
     lwd=2, col="blue", ylim=c(-0.15, 0.15), ylab="Returns")
abline(h=0)
hist(msftDailyRetS, main="", col="cornflowerblue", 
     xlab="returns")
hist(gwnDaily, main="", col="cornflowerblue", 
     xlab="returns", breaks=msftDailyHist$breaks)

# ---- 5.1.3.2 Smoothed histogram
par(mfrow=c(1,1))
MSFT.density = density(msftMonthlyRetS)
hist(msftMonthlyRetS, main="", xlab="Microsoft Monthly Returns",
     col="cornflowerblue", probability=TRUE, ylim=c(0,5.5))
points(MSFT.density,type="l", col="orange", lwd=2)

# ---- 5.1.3.3 Empirical CDF
Fhat.0 = sum(msftMonthlyRetS <= 0)/nrow(msftMonthlyRetS) 
Fhat.0

# ---- 5.1.3.3 Empirical CDF
plot(ecdf(coredata(msftMonthlyRetS)), main="", col="blue")

# ---- 5.1.3.4 Empirical quantiles/percentiles
apply(msftSp500MonthlyRetS, 2, quantile)

# ---- 5.1.3.4 Empirical quantiles/percentiles
args(apply)

# ---- 5.1.3.4 Empirical quantiles/percentiles
apply(msftSp500MonthlyRetS, 2, quantile, probs=c(0.01,0.05))

# ---- 5.1.3.4 Empirical quantiles/percentiles
med = apply(msftSp500MonthlyRetS, 2, median)
iqr = apply(msftSp500MonthlyRetS, 2, IQR)
rbind(med, iqr)

# ---- 5.1.3.5 Historical/Empirical VaR
W = 100000
msftQuantiles = quantile(msftMonthlyRetS, probs=c(0.01, 0.05))
sp500Quantiles = quantile(sp500MonthlyRetS, probs=c(0.01, 0.05))
msftVaR = -W*msftQuantiles
sp500VaR = -W*sp500Quantiles
cbind(msftVaR, sp500VaR)

# ---- 5.1.4 QQ-plots
library(car)

# ---- 5.1.4 QQ-plots
qqPlot(coredata(msftMonthlyRetS), distribution="t", 
       df=5, ylab="MSFT quantiles", envelope=FALSE)

# ---- 5.1.5 Shape Characteristics of the Empirical Distribution
statsMonthly = rbind(apply(msftSp500MonthlyRetS, 2, mean),
                     apply(msftSp500MonthlyRetS, 2, var),
                     apply(msftSp500MonthlyRetS, 2, sd),
                     apply(msftSp500MonthlyRetS, 2, skewness),
                     apply(msftSp500MonthlyRetS, 2, kurtosis))
rownames(statsMonthly) = c("Mean", "Variance", "Std Dev",
                           "Skewness",  "Excess Kurtosis")
round(statsMonthly, digits=4)

# ---- 5.1.5 Shape Characteristics of the Empirical Distribution
statsDaily = rbind(apply(msftSp500DailyRetS, 2, mean),
                   apply(msftSp500DailyRetS, 2, var),
                   apply(msftSp500DailyRetS, 2, sd),
                   apply(msftSp500DailyRetS, 2, skewness),
                   apply(msftSp500DailyRetS, 2, kurtosis))
rownames(statsDaily) = rownames(statsMonthly)
round(statsDaily, digits=4)

# ---- 5.1.5 Shape Characteristics of the Empirical Distribution
20*statsDaily["Mean", ]

# ---- 5.1.5 Shape Characteristics of the Empirical Distribution
sqrt(20)*statsDaily["Std Dev", ]

# ---- 5.1.6 Outliers
gwnMonthlyOutlier = gwnMonthly
gwnMonthlyOutlier[20] = -sd(gwnMonthly)*6

# ---- 5.1.7 Box plots
dataToPlot = merge(msftMonthlyRetS, msftMonthlyRetC, 
                   sp500MonthlyRetS, sp500MonthlyRetC) 
colnames(dataToPlot) = c("msftRetS", "msftRetC", 
                         "sp500RetS", "sp500RetC") 
boxplot(coredata(dataToPlot), main="Simple vs. CC Monthly Returns",         
        col="cornflowerblue")

# ---- 5.2.1 Sample Autocovariances and Autocorrelations
acf(coredata(msftMonthlyRetS), lag.max=5, plot=FALSE)

# ---- 5.2.1 Sample Autocovariances and Autocorrelations
acf(coredata(msftDailyRetS), lag.max=5, plot=FALSE)

# ---- 5.2.1 Sample Autocovariances and Autocorrelations
par(mfrow=c(2,2))
acf(coredata(msftMonthlyRetS), main="msftMonthlyRetS", lwd=2)
acf(coredata(sp500MonthlyRetS), main="sp500MonthlyRetS", lwd=2)
acf(coredata(msftDailyRetS), main="msftDailyRetS", lwd=2)
acf(coredata(sp500DailyRetS), main="sp500DailyRetS", lwd=2)

# ---- 5.3.1 Scatterplots
par(mfrow=c(1,2)) 
plot(coredata(sp500MonthlyRetS),coredata(msftMonthlyRetS),
     main="Monthly returns", xlab="S&P500", ylab="MSFT", lwd=2,
     pch=16, cex=1.25, col="blue") 
abline(v=mean(sp500MonthlyRetS))   
abline(h=mean(msftMonthlyRetS)) 
plot(coredata(sp500DailyRetS),coredata(msftDailyRetS),           
     main="Daily returns", xlab="S&P500", ylab="MSFT", lwd=2, 
     pch=16, cex=1.25, col="blue") 
abline(v=mean(sp500DailyRetS))   
abline(h=mean(msftDailyRetS))

# ---- 5.3.1 Scatterplots
dataToPlot = merge(gwnMonthly,msftMonthlyRetS,sp500MonthlyRetS)
pairs(coredata(dataToPlot), col="blue", pch=16, cex=1.25, cex.axis=1.25)

# ---- 5.3.2 Sample covariance and correlation
cov(sp500MonthlyRetS, msftMonthlyRetS)

# ---- 5.3.2 Sample covariance and correlation
cor(sp500MonthlyRetS, msftMonthlyRetS)

# ---- 5.3.2 Sample covariance and correlation
cov(sp500DailyRetS, msftDailyRetS)

# ---- 5.3.2 Sample covariance and correlation
cor(sp500DailyRetS, msftDailyRetS)

# ---- 5.3.2 Sample covariance and correlation
cov(msftSp500MonthlyRetS)

# ---- 5.3.2 Sample covariance and correlation
cor(msftSp500MonthlyRetS)

# ---- 5.3.2 Sample covariance and correlation
cov2cor(cov(msftSp500MonthlyRetS))

# ---- 5.3.2 Sample covariance and correlation
dataToPlot = merge(gwnMonthly, msftMonthlyRetS, sp500MonthlyRetS)
cor.mat = cor(dataToPlot)
corrplot.mixed(cor.mat, lower="number", upper="ellipse")

# ---- 5.3.3 Sample cross-lag covariances and correlations
Ghat = acf(coredata(msftSp500MonthlyRetS), type="covariance",
           lag.max=5, plot=FALSE) 
Chat = acf(coredata(msftSp500MonthlyRetS), type="correlation", 
           lag.max=5, plot=FALSE) 
names(Ghat)

# ---- 5.3.3 Sample cross-lag covariances and correlations
# Chat0 
Chat$acf[1,,]

# ---- 5.3.3 Sample cross-lag covariances and correlations
# Chat1 
Chat$acf[2,,]

# ---- 5.3.3 Sample cross-lag covariances and correlations
Chat

# ---- 5.3.3 Sample cross-lag covariances and correlations
plot(Chat, lwd=2)

# ---- 5.4 Rolling descriptive statistics
args(zoo:::rollapply.zoo)

# ---- 5.4 Rolling descriptive statistics
roll.data = merge(msftMonthlyRetS,sp500MonthlyRetS,gwnMonthly)
colnames(roll.data) = c("MSFT", "SP500", "GWN")
roll.muhat = rollapply(roll.data, width=24, by=1, by.column=TRUE,                       
                       FUN=mean, align="right") 
class(roll.muhat)

# ---- 5.4 Rolling descriptive statistics
head(roll.muhat, n=3)

# ---- 5.4 Rolling descriptive statistics
head(na.omit(roll.muhat), n=3)

# ---- 5.4 Rolling descriptive statistics
tail(na.omit(roll.muhat), n=3)

# ---- 5.4 Rolling descriptive statistics
plot(roll.muhat, main="", multi.panel=FALSE, lwd=2, 
     col=c("black", "red", "green"), lty=c("solid", "solid", "solid"), 
     major.ticks="years", grid.ticks.on="years",
     legend.loc = "topright")

# ---- 5.4 Rolling descriptive statistics
ans = apply(na.omit(roll.muhat),2,range)
rownames(ans) = c("Min", "Max")
ans

# ---- 5.4 Rolling descriptive statistics
roll.sigmahat = rollapply(roll.data,width=24, by=1, by.column=TRUE,
                          FUN=sd, align="right")

# ---- 5.4 Rolling descriptive statistics
ans = apply(na.omit(roll.sigmahat),2,range)
rownames(ans) = c("Min", "Max")
ans

# ---- 5.4 Rolling descriptive statistics
rhohat = function(x) {   
   corhat = cor(x)   
   corhat.vals = corhat[lower.tri(corhat)]   
   names(corhat.vals) = c("MSFT.SP500", "MSFT.GWN", "SP500.GWN")   
   corhat.vals 
}

# ---- 5.4 Rolling descriptive statistics
roll.rhohat = rollapply(roll.data, width=24, FUN=rhohat,                          
   by=1, by.column=FALSE, align="right") 
head(na.omit(roll.rhohat),n=3)

# ---- 5.4 Rolling descriptive statistics
ans = apply(na.omit(roll.rhohat),2,range)
rownames(ans) = c("Min", "Max")
ans

# ---- 5.7 Problems: Descriptive Statistics
library(IntroCompFinR)
library(corrplot)
library(PerformanceAnalytics)
library(xts)
options(digits = 3)
Sys.setenv(TZ="UTC")

# ---- 5.7 Problems: Descriptive Statistics
data(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = merge(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = to.monthly(fiveStocks, OHLC=FALSE)

# ---- 5.7 Problems: Descriptive Statistics
head(fiveStocks, n=3)

# ---- 5.7 Problems: Descriptive Statistics
tail(fiveStocks, n=3)

# ---- 5.7 Problems: Descriptive Statistics
fiveStocksRet = na.omit(Return.calculate(fiveStocks, method = "simple"))
head(fiveStocksRet, n=3)

# ---- 5.8.1 Exercise 5.8
suppressPackageStartupMessages(library(IntroCompFinR))
suppressPackageStartupMessages(library(corrplot))
suppressPackageStartupMessages(library(PerformanceAnalytics))
suppressPackageStartupMessages(library(xts))
suppressPackageStartupMessages(library(knitr))
options(digits = 3)
Sys.setenv(TZ="UTC")

# ---- 5.8.1 Exercise 5.8
data(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = merge(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = to.monthly(fiveStocks, OHLC=FALSE)

# ---- 5.8.1 Exercise 5.8
head(fiveStocks, n=3)

# ---- 5.8.1 Exercise 5.8
tail(fiveStocks, n=3)

# ---- 5.8.1 Exercise 5.8
fiveStocksRet = na.omit(Return.calculate(fiveStocks, method = "simple"))
head(fiveStocksRet, n=3)

# ---- 5.8.1 Exercise 5.8
my.panel <- function(...) {
  lines(...)
  abline(h=0)
}

# ---- 5.8.1 Exercise 5.8
plot.zoo(fiveStocksRet, main="Monthly Returns on 5 NW Stocks", 
         panel=my.panel, lwd=2, col="blue")

# ---- 5.8.1 Exercise 5.8
plot.zoo(fiveStocksRet, main="Monthly Returns on 5 NW Stocks",
         plot.type = "single",lwd=2, col=1:5)
legend(x="topright", legend = colnames(fiveStocksRet), lty="solid", col=1:5, lwd=2)

# ---- 5.8.1 Exercise 5.8
equityCurves = cumprod(1 + fiveStocksRet)  
plot.zoo(equityCurves, plot.type="single", ylab="Cumulative Returns",col=1:5, lwd=2)
legend(x="topleft", legend=colnames(equityCurves),col=1:5, lwd=2)

# ---- 5.8.1 Exercise 5.8
fourPanelPlot(fiveStocksRet[, "AMZN"])

# ---- 5.8.1 Exercise 5.8
fourPanelPlot(fiveStocksRet[, "BA"])

# ---- 5.8.1 Exercise 5.8
fourPanelPlot(fiveStocksRet[, "COST"])

# ---- 5.8.1 Exercise 5.8
fourPanelPlot(fiveStocksRet[, "JWN"])

# ---- 5.8.1 Exercise 5.8
fourPanelPlot(fiveStocksRet[, "SBUX"])

# ---- 5.8.1 Exercise 5.8
boxplot(coredata(fiveStocksRet), col=1:5)

# ---- 5.8.1 Exercise 5.8
muhat.vals = colMeans(fiveStocksRet)
sd.vals = apply(fiveStocksRet, 2, sd)
skew.vals = apply(fiveStocksRet, 2, skewness)
ekurt.vals = apply(fiveStocksRet, 2, kurtosis)
stats.mat = rbind(muhat.vals, 
                  sd.vals,
                  skew.vals,
                  ekurt.vals)
rownames(stats.mat) = c("Mean", "Std Dev", "Skewness", 
                        "Excess Kurtosis")
stats.mat

# ---- 5.8.1 Exercise 5.8
plot(sd.vals, muhat.vals, ylab="mean", xlab="volatilty",
     pch=16, col=1:5, cex=1.5, ylim=c(0, 0.04), xlim=c(0, 0.2))
text(sd.vals, muhat.vals, labels=colnames(fiveStocksRet), pos=4)

# ---- 5.8.1 Exercise 5.8
12*muhat.vals

# ---- 5.8.1 Exercise 5.8
sqrt(12)*sd.vals

# ---- 5.8.1 Exercise 5.8
q.vals = apply(fiveStocksRet, 2, quantile, prob=c(0.01,0.05))
q.vals

# ---- 5.8.1 Exercise 5.8
W0 = 100000
VaR.values = q.vals*W0
VaR.values

# ---- 5.8.1 Exercise 5.8
pairs(coredata(fiveStocksRet))

# ---- 5.8.1 Exercise 5.8
cor.mat = cor(fiveStocksRet)
corrplot.mixed(cor.mat, lower="number", upper="ellipse")

# ---- 5.8.1 Exercise 5.8
cov.mat = cov(fiveStocksRet)
cov.mat

# ---- 5.8.1 Exercise 5.8
cor.mat
