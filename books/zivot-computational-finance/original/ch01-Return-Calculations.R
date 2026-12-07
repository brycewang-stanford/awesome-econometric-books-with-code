# ---- 1.1.1 Future value, present value and simple interest
V = 1000 
R = 0.03 
FV1 = V*(1 + R) 
FV5 = V*(1 + R)^5 
FV10 = V*(1 + R)^10
c(FV1, FV5, FV10)

# ---- 1.1.1 Future value, present value and simple interest
R = seq(0.01, 0.10, by=0.01) 
nExact = log(2)/log(1 + R) 
nRule70 = 0.7/R 
cbind(R, nExact, nRule70)

# ---- 1.1.2 Multiple compounding periods
V = 1000 
R = 0.1 
m = c(1, 2, 4, 356, 10000) 
FV = V*(1 + R/m)^(m) 
print(cbind(m, FV), digits=7)

# ---- 1.1.2 Multiple compounding periods
print(V*exp(R), digits=7)

# ---- 1.1.3 Effective annual rate
RA = FV/V - 1  
print(cbind(m, FV, RA), digits=7)

# ---- 1.1.3 Effective annual rate
print(exp(R) - 1, digits=7)

# ---- 1.2.2 Simple returns
P0 = 90 
Pm1 = 85 
R0 = (P0 - Pm1)/Pm1 
c(R0,1 + R0)

# ---- 1.2.2.1 Multi-period returns
Pm2 = 80 
# create vector of prices
P = c(Pm2, Pm1, P0) 
# calculate vector of 1-month returns from vector of prices 
R = (P[2:3] - P[1:2])/P[1:2] 
R

# ---- 1.2.2.1 Multi-period returns
# calculate 2-month return from 2 1-month returns 
(1 + R[1])*(1 + R[2]) - 1

# ---- 1.2.2.1 Multi-period returns
# same calculation vectorized using R function cumprod() 
cumprod(1+R) - 1

# ---- 1.2.3.1 One-period returns
c(log(1 + R0), log(P0) - log(Pm1))

# ---- 1.2.3.2 Multi-period returns
p = log(P) 
r = log(1 + R) 
c(r[1] + r[2], sum(r), p[3] - p[1], diff(p, 2))

# ---- 1.3 Portfolios and Portfolio Returns
P.msft = c(85, 90) 
P.sbux = c(30, 28) 
V = P.msft[1]*10 + P.sbux[1]*10
x.msft = 10*P.msft[1]/V 
x.sbux = 10*P.sbux[1]/V 
R.msft = (P.msft[2] - P.msft[1])/P.msft[1] 
R.sbux = (P.sbux[2] - P.sbux[1])/P.sbux[1] 
R.p = x.msft*R.msft + x.sbux*R.sbux 
V1 = V*(1 + R.p) 
c(R.p, x.msft*R.msft, x.sbux*R.sbux, V1)

# ---- 1.3.1.1 No rebalancing of portolio weights
s.A = 100
s.B = 50
P.A = c(5,7,6,7)
V.A = s.A*P.A
P.B = c(10, 11, 12, 8)
V.B = s.B*P.B
V.p = V.A + V.B
table.vals = cbind(P.A, V.A, P.B, V.B, V.p)
rownames(table.vals) = c("t-3", "t-2", "t-1", "t")
table.vals

# ---- 1.3.1.1 No rebalancing of portolio weights
R.A = (V.A[2:4] - V.A[1:3])/V.A[1:3]
R.B = (V.B[2:4] - V.B[1:3])/V.B[1:3]
R.p = (V.p[2:4] - V.p[1:3])/V.p[1:3]
table.returns = cbind(R.A, R.B, R.p)
rownames(table.returns) =  c("t-2", "t-1", "t")
table.returns

# ---- 1.3.1.1 No rebalancing of portolio weights
x.A = V.A/V.p
x.B = V.B/V.p
table.weights = cbind(x.A, x.B)
rownames(table.weights) = c("t-3", "t-2", "t-1", "t")
table.weights

# ---- 1.3.1.1 No rebalancing of portolio weights
R.p = x.A[1:3]*R.A + x.B[1:3]*R.B
R.p

# ---- 1.3.1.1 No rebalancing of portolio weights
ctr.A = (V.A[2:4] - V.A[1:3])/V.p[1:3]
ctr.B = (V.B[2:4] - V.B[1:3])/V.p[1:3]
table.ctr = cbind(ctr.A, ctr.B, ctr.A+ctr.B)
colnames(table.ctr)[3] = "R.p"
rownames(table.ctr) = c("t-2", "t-1", "t")
table.ctr

# ---- 1.3.1.1 No rebalancing of portolio weights
ctr.A = x.A[1:3]*R.A
ctr.B = x.B[1:3]*R.B
table.ctr = cbind(ctr.A, ctr.B, R.p)
rownames(table.ctr) = c("t-2", "t-1", "t")
table.ctr

# ---- 1.3.1.1 No rebalancing of portolio weights
table.returns[, c("R.A", "R.B")]

# ---- 1.3.1.1 No rebalancing of portolio weights
V.A = V.B = V.p = rep(0, 4)
V.p[1] = 1000
V.A[1] = V.B[1] = 0.5*V.p[1]
V.A[2:4] = cumprod(1+R.A)*V.A[1]
V.B[2:4] = cumprod(1+R.B)*V.B[1]
V.p[2:4] = V.A[2:4] + V.B[2:4]
table.vals = cbind(V.A, V.B, V.p)
rownames(table.vals) = c("t-3", "t-2", "t-1", "t")
table.vals

# ---- 1.3.1.1 No rebalancing of portolio weights
x.A = V.A/V.p
x.B = V.B/V.p
table.weights = cbind(x.A, x.B)
rownames(table.weights) = c("t-3", "t-2", "t-1", "t")
table.weights

# ---- 1.3.1.1 No rebalancing of portolio weights
diff(table.vals[, "V.p"])/table.vals[1:3, "V.p"]

# ---- 1.3.1.1 No rebalancing of portolio weights
x.A[1:3]*R.A + x.B[1:3]*R.B

# ---- 1.3.1.2 Constant portfolio weights
value.table = matrix(0, 4, 3)
rownames(value.table) = c("t-3", "t-2", "t-1", "t")
colnames(value.table) = c("V.A", "V.B", "V.p")
value.table["t-3", ] = c(V.A[1], V.B[1], V.p[1])
for (t in 2:4) {
  value.table[t, "V.A"] = value.table[t-1, "V.A"]*(1 + R.A[t-1])
  value.table[t, "V.B"] = value.table[t-1, "V.B"]*(1 + R.B[t-1])
  value.table[t, "V.p"] = value.table[t, "V.A"] + value.table[t, "V.B"]
  RB = max(value.table[t, "V.A"], value.table[t, "V.B"]) - value.table[t, "V.p"]/2
  if (value.table[t, "V.A"] > value.table[t, "V.B"]) {
    value.table[t, "V.A"] = value.table[t, "V.A"] - RB
    value.table[t, "V.B"] = value.table[t, "V.B"] + RB
    }
  else{
    value.table[t, "V.A"] = value.table[t, "V.A"] + RB
    value.table[t, "V.B"] = value.table[t, "V.B"] - RB
  }
  value.table[t, "V.p"] = value.table[t, "V.A"] + value.table[t, "V.B"]
}
value.table

# ---- 1.3.1.2 Constant portfolio weights
diff(value.table[, "V.p"])/value.table[1:3, "V.p"]

# ---- 1.3.1.2 Constant portfolio weights
0.5*R.A + 0.5*R.B

# ---- 1.4.1 Representing time series data using xts objects
#install.packages("IntroCompFinR", repos="http://R-Forge.R-project.org")
suppressPackageStartupMessages(library(IntroCompFinR))
suppressPackageStartupMessages(library(xts))
suppressPackageStartupMessages(library(methods))
data(msftDailyPrices, sbuxDailyPrices)
head(cbind(msftDailyPrices,sbuxDailyPrices), 3)

# ---- 1.4.1 Representing time series data using xts objects
class(msftDailyPrices)

# ---- 1.4.1 Representing time series data using xts objects
matrix.data = coredata(msftDailyPrices)
head(matrix.data, 3)

# ---- 1.4.1 Representing time series data using xts objects
date.index = index(msftDailyPrices)
head(date.index, 3)

# ---- 1.4.1 Representing time series data using xts objects
class(date.index)

# ---- 1.4.1 Representing time series data using xts objects
as.numeric(date.index[1])

# ---- 1.4.1 Representing time series data using xts objects
msftDailyPrices["2014-01-03"]

# ---- 1.4.1 Representing time series data using xts objects
msftDailyPrices["2014-01-03::2014-01-07"]

# ---- 1.4.1 Representing time series data using xts objects
msftDailyPrices["2014-01"]

# ---- 1.4.1 Representing time series data using xts objects
msftSbuxDailyPrices = merge(msftDailyPrices, sbuxDailyPrices) 
head(msftSbuxDailyPrices, n=3)

# ---- 1.4.1.1 Basic calculations on xts objects.
msftDailyLogPrices = log(msftDailyPrices)
head(msftDailyLogPrices, 3)

# ---- 1.4.1.1 Basic calculations on xts objects.
msftPlusSbuxDailyPrices = msftDailyPrices + sbuxDailyPrices
colnames(msftPlusSbuxDailyPrices) = "MSFT+SBUX"
head(msftPlusSbuxDailyPrices,3)

# ---- 1.4.1.1 Basic calculations on xts objects.
mean(msftDailyPrices)

# ---- 1.4.1.1 Basic calculations on xts objects.
mean(coredata(msftDailyPrices))

# ---- 1.4.1.2 Changing the frequency of an xts object
msftMonthlyPrices = to.monthly(msftDailyPrices, OHLC=FALSE) 
sbuxMonthlyPrices = to.monthly(sbuxDailyPrices, OHLC=FALSE)
msftSbuxMonthlyPrices = to.monthly(msftSbuxDailyPrices, OHLC=FALSE) 
head(msftMonthlyPrices, 3)

# ---- 1.4.1.2 Changing the frequency of an xts object
head(to.monthly(msftDailyPrices, OHLC=FALSE, indexAt="lastof"), 3)

# ---- 1.4.1.2 Changing the frequency of an xts object
msftWeeklyPrices = to.weekly(msftDailyPrices, OHLC=FALSE, indexA="lastof")
head(msftWeeklyPrices, 3)

# ---- 1.4.1.2 Changing the frequency of an xts object
head(weekdays(index(msftWeeklyPrices)),3)

# ---- 1.4.1.3 Plotting xts objects with plot.xts() and plot.zoo
plot(msftSbuxMonthlyPrices, main="Monthly Closing Prices", 
     legend.loc="topleft")

# ---- 1.4.1.3 Plotting xts objects with plot.xts() and plot.zoo
plot(msftSbuxMonthlyPrices, main="Monthly Closing Prices", 
     multi.panel=TRUE)

# ---- 1.4.1.3 Plotting xts objects with plot.xts() and plot.zoo
plot.zoo(msftSbuxMonthlyPrices, plot.type="single", 
         main="Monthly Closing Prices",         
         lwd = 2, col=c("black", "red"), ylab="Price") 
grid() 
legend(x="topleft", legend=colnames(msftSbuxMonthlyPrices),         
      lwd = 2, col=c("black", "red"))

# ---- 1.4.1.3 Plotting xts objects with plot.xts() and plot.zoo
plot.zoo(msftSbuxMonthlyPrices, plot.type="multiple", main="",
         lwd = 2, col=c("black", "red"), cex.axis=0.8)

# ---- 1.4.1.4 Ploting xts objects using autoplot() from ggplot2
library(ggplot2)
autoplot(msftSbuxDailyPrices, facets = NULL) +
  ggtitle("Daily Closing Prices") +
  ylab("Closing Price Per Share") +
  xlab("Year")

# ---- 1.4.1.4 Ploting xts objects using autoplot() from ggplot2
autoplot(msftSbuxDailyPrices, facets = Series ~ .) +
  ggtitle("Daily Closing Prices") +
  ylab("Closing Price Per Share") +
  xlab("Year")

# ---- 1.4.2.1 Brute force return calculations
sbuxMonthlyReturns = diff(sbuxMonthlyPrices)/stats::lag(sbuxMonthlyPrices)
head(sbuxMonthlyReturns, n=3)

# ---- 1.4.2.1 Brute force return calculations
head(sbuxMonthlyPrices/stats::lag(sbuxMonthlyPrices) - 1, n=3)

# ---- 1.4.2.1 Brute force return calculations
head(na.omit(sbuxMonthlyReturns), n=3)

# ---- 1.4.2.1 Brute force return calculations
head(sbuxMonthlyReturns[-1], n=3)

# ---- 1.4.2.1 Brute force return calculations
sbuxMonthlyReturnsC = na.omit(log(1 + sbuxMonthlyReturns))
head(sbuxMonthlyReturnsC, n=3)

# ---- 1.4.2.1 Brute force return calculations
sbuxMonthlyReturnsC = na.omit(diff(log(sbuxMonthlyPrices))) 
head(sbuxMonthlyReturnsC, n=3)

# ---- 1.4.2.1 Brute force return calculations
msftSbuxMonthlyReturns = diff(msftSbuxMonthlyPrices)/stats::lag(msftSbuxMonthlyPrices)
head(msftSbuxMonthlyReturns, n=3)

# ---- 1.4.2.1 Brute force return calculations
msftSbuxMonthlyReturnsC = diff(log(msftSbuxMonthlyPrices))
head(msftSbuxMonthlyReturnsC, n=3)

# ---- 1.4.2.2 Calculating returns using Return.calculate()
suppressPackageStartupMessages(library(PerformanceAnalytics))
# Simple returns
sbuxMonthlyReturns = Return.calculate(sbuxMonthlyPrices) 
head(sbuxMonthlyReturns, n=3)

# ---- 1.4.2.2 Calculating returns using Return.calculate()
# CC returns 
sbuxMonthlyReturnsC = Return.calculate(sbuxMonthlyPrices, method="log") 
head(sbuxMonthlyReturnsC, n=3)

# ---- 1.4.2.2 Calculating returns using Return.calculate()
msftSbuxMonthlyReturns = Return.calculate(msftSbuxMonthlyPrices)
head(msftSbuxMonthlyReturns, 3)

# ---- 1.4.2.3 Equity curves
msftMonthlyReturns = na.omit(Return.calculate(msftMonthlyPrices))
sbuxMonthlyReturns = na.omit(Return.calculate(sbuxMonthlyPrices))
equityCurveMsft = cumprod(1 + msftMonthlyReturns)  
equityCurveSbux = cumprod(1 + sbuxMonthlyReturns)  
dataToPlot = merge(equityCurveMsft, equityCurveSbux)
plot(dataToPlot, main="Monthly Equity Curves", legend.loc="topleft")

# ---- 1.4.3.1 Constant portfolio weights
x.msft = x.sbux = 0.5
msftMonthlyReturns = na.omit(Return.calculate(msftMonthlyPrices))
sbuxMonthlyReturns = na.omit(Return.calculate(sbuxMonthlyPrices))
equalWeightPortMonthlyReturns = x.msft*msftMonthlyReturns + 
  x.sbux*sbuxMonthlyReturns
head(equalWeightPortMonthlyReturns, 3)

# ---- 1.4.3.1 Constant portfolio weights
equalWeightPortMonthlyReturns = 
  Return.portfolio(na.omit(msftSbuxMonthlyReturns), 
                   weights = c(x.msft, x.sbux),
                   rebalance_on = "months")
head(equalWeightPortMonthlyReturns, 3)

# ---- 1.4.3.1 Constant portfolio weights
equalWeightPortMonthlyReturns = 
  Return.portfolio(na.omit(msftSbuxMonthlyReturns),
                   weights = c(x.msft, x.sbux),
                   rebalance_on = "months",
                   contribution = TRUE)
head(equalWeightPortMonthlyReturns, 3)

# ---- 1.4.3.1 Constant portfolio weights
equalWeightPortMonthlyReturns = 
  Return.portfolio(na.omit(msftSbuxMonthlyReturns),
                   weights = c(x.msft, x.sbux),
                   rebalance_on = "months",
                   verbose = TRUE)
names(equalWeightPortMonthlyReturns)

# ---- 1.4.3.1 Constant portfolio weights
head(equalWeightPortMonthlyReturns$BOP.Weight, 3)

# ---- 1.4.3.1 Constant portfolio weights
head(equalWeightPortMonthlyReturns$EOP.Weight, 3)

# ---- 1.4.3.2 Buy-and-hold portfolio
buyHoldPortMonthlyReturns = 
  Return.portfolio(na.omit(msftSbuxMonthlyReturns),
                   weights = c(x.msft, x.sbux))
head(buyHoldPortMonthlyReturns, 3)

# ---- 1.4.3.3 Periodic rebalancing
equalWeightQtrPortMonthlyReturns = 
  Return.portfolio(na.omit(msftSbuxMonthlyReturns),
                   weights = c(x.msft, x.sbux),
                   rebalance_on = "quarters")
head(equalWeightQtrPortMonthlyReturns, 3)

# ---- 1.4.4 Downloading financial data from the internet
options("getSymbols.warning4.0"=FALSE)
suppressPackageStartupMessages(library(quantmod))
getSymbols(Symbols = c("AMZN", "GOOG"), from="2007-01-03", to="2020-01-03",
           auto.assign=TRUE, warnings=FALSE)

# ---- 1.4.4 Downloading financial data from the internet
class(AMZN)

# ---- 1.4.4 Downloading financial data from the internet
head(AMZN, 3)

# ---- 1.4.4 Downloading financial data from the internet
head(GOOG, 3)
