# ---- 13 Portfolio Theory with Short Sales Constraints
suppressPackageStartupMessages(library(IntroCompFinR))
suppressPackageStartupMessages(library(PerformanceAnalytics))
suppressPackageStartupMessages(library(quadprog))
options(digits=3)

# ---- 13.2.1 Two Risky Assets
mu.A = 0.175 
sig.A = 0.258 
sig2.A = sig.A^2 
mu.B = 0.055 
sig.B = 0.115 
sig2.B = sig.B^2 
rho.AB = -0.164 
sig.AB = rho.AB*sig.A*sig.B
assetNames = c("Asset A", "Asset B") 
mu.vals = c(mu.A, mu.B) 
names(mu.vals) = assetNames 
Sigma = matrix(c(sig2.A, sig.AB, sig.AB, sig2.B), 2, 2) 
colnames(Sigma) = rownames(Sigma) = assetNames

# ---- 13.2.1 Two Risky Assets
x.A = seq(from=-0.4, to=1.4, by=0.1) 
x.B = 1 - x.A 
n.port = length(x.A) 
names(x.A) = names(x.B) = paste("p", 1:n.port, sep=".") 
mu.p = x.A*mu.A + x.B*mu.B 
sig2.p = x.A^2 * sig2.A + x.B^2 * sig2.B + 2*x.A*x.B*sig.AB 
sig.p = sqrt(sig2.p)

# ---- 13.2.1 Two Risky Assets
cex.val = 1.5 
plot(sig.p, mu.p, type="b", pch=16, cex = cex.val,      
ylim=c(0, max(mu.p)), xlim=c(0, max(sig.p)),      
xlab=expression(sigma[p]), ylab=expression(mu[p]), cex.lab=cex.val,      
col=c(rep("lightblue", 4), rep("black", 11), rep("lightblue", 4))) 
text(x=sig.A, y=mu.A, labels="Asset A", pos=4, cex = cex.val) 
text(x=sig.B, y=mu.B, labels="Asset B", pos=4, cex = cex.val)

# ---- 13.2.1 Two Risky Assets
longOnly = rbind(x.A[5:15], x.B[5:15]) 
rownames(longOnly) = assetNames 
longOnly

# ---- 13.2.1 Two Risky Assets
longShort = rbind(x.A[c(1:4, 16:19)], x.B[c(1:4, 16:19)]) 
rownames(longShort) = assetNames 
longShort

# ---- 13.2.1.1 Short sales constraints and the global minimum variance portfolio
library(IntroCompFinR)
gmin.port = globalMin.portfolio(mu.vals, Sigma) 
gmin.port

# ---- 13.2.1.1 Short sales constraints and the global minimum variance portfolio
sig.B/sig.A

# ---- 13.2.1.1 Short sales constraints and the global minimum variance portfolio
rho.AB = 0.8 
sig.AB = rho.AB*sig.A*sig.B 
Sigma = matrix(c(sig2.A, sig.AB, sig.AB, sig2.B), 2, 2) 
gmin.port = globalMin.portfolio(mu.vals, Sigma) 
gmin.port

# ---- 13.2.2 One risky asset and a risk-free asset
r.f = 0.03 
x.A = seq(from=-1.4, to=1.4, by=0.1) 
mu.p.A = r.f + x.A*(mu.A - r.f) 
sig.p.A = abs(x.A)*sig.A 
plot(sig.p.A, mu.p.A, type="b", ylim=c(min(mu.p.A), max(mu.p.A)),      
xlim=c(-0.01, max(sig.p.A)), pch=16, cex = cex.val,      
xlab=expression(sigma[p]), ylab=expression(mu[p]), cex.lab = cex.val,      
col=c(rep("lightblue", 14), rep("black", 11), rep("lightblue", 4))) 
abline(h=0) 
text(x=sig.A, y=mu.A, labels="Asset A", pos=4, cex = cex.val) 
text(x=0, y=r.f, labels=expression(r[f]), pos=2, cex = cex.val)

# ---- 13.2.3 Two risky assets and risk-free asset
rho.AB = -0.164 
sig.AB = rho.AB*sig.A*sig.B 
Sigma = matrix(c(sig2.A, sig.AB, sig.AB, sig2.B), 2, 2) 
r.f = 0.03 
tan.port = tangency.portfolio(mu.vals, Sigma, r.f) 
summary(tan.port, r.f)

# ---- 13.2.3 Two risky assets and risk-free asset
# risky asset only portfolios
x.A = seq(from=0, to=1, by=0.1) 
x.B = 1 - x.A 
mu.p = x.A*mu.A + x.B*mu.B 
sig2.p = x.A^2 * sig2.A + x.B^2 * sig2.B + 2*x.A*x.B*sig.AB 
sig.p = sqrt(sig2.p) 
# T-bills plus tangency 
x.tan = seq(from=0, to=2.4, by=0.1) 
mu.p.tan.tbill = r.f + x.tan*(tan.port$er - r.f) 
sig.p.tan.tbill = x.tan*tan.port$sd
# global minimum variance portfolio
gmin.port = globalMin.portfolio(mu.vals, Sigma)
# plot efficient portfolios 
plot(sig.p, mu.p, type="b", pch=16, cex = cex.val,      
     ylim=c(0, 0.20), xlim=c(-0.01, 0.35),      
     xlab=expression(sigma[p]), ylab=expression(mu[p]), cex.lab = cex.val) 
text(x=sig.A, y=mu.A, labels="Asset A", pos=4, cex = cex.val) 
text(x=sig.B, y=mu.B, labels="Asset B", pos=4, cex = cex.val) 
text(x=0, y=r.f, labels=expression(r[f]), pos=2, cex = cex.val) 
text(x=tan.port$sd, y=tan.port$er, labels="Tangency", pos=2, cex = cex.val) 
text(gmin.port$sd, gmin.port$er, labels="Global Min", pos = 4,       
     cex = cex.val)
points(sig.p.tan.tbill, mu.p.tan.tbill, type="l", col="green",         
       lwd=2, cex = cex.val)

# ---- 13.2.3 Two risky assets and risk-free asset
rho.AB = 0.7 
sig.AB = rho.AB*sig.A*sig.B 
Sigma = matrix(c(sig2.A, sig.AB, sig.AB, sig2.B), 2, 2) 
r.f = 0.01 
tan.port = tangency.portfolio(mu.vals, Sigma, r.f) 
summary(tan.port, r.f)

# ---- 13.2.3 Two risky assets and risk-free asset
(mu.A - r.f)/sig.A

# ---- 13.3.1 Multiple risky assets
asset.names <- c("MSFT", "NORD", "SBUX")
mu.vec = c(0.0427, 0.0015, 0.0285)
names(mu.vec) = asset.names
sigma.mat = matrix(c(0.0100, 0.0018, 0.0011,
           0.0018, 0.0109, 0.0026,
           0.0011, 0.0026, 0.0199),
         nrow=3, ncol=3)
dimnames(sigma.mat) = list(asset.names, asset.names)
sd.vec = sqrt(diag(sigma.mat))
r.f=0.005

# ---- 13.3.1 Multiple risky assets
set.seed(123) 
x.msft = runif(400, min=0, max=1) 
x.nord = runif(400, min=0, max=1) 
x.sbux = 1 - x.msft - x.nord 
long.only = which(x.sbux > 0) 
x.msft = x.msft[long.only] 
x.nord = x.nord[long.only] 
x.sbux = x.sbux[long.only]
length(long.only)

# ---- 13.3.1 Multiple risky assets
library(PerformanceAnalytics)
chart.StackedBar(cbind(x.msft, x.nord, x.sbux),                   
                 main="Random long-only portfolio weight vectors",                             xlab = "portfolio", ylab = "weights",
                 xaxis.labels=as.character(1:length(long.only)))

# ---- 13.3.1 Multiple risky assets
plot(sd.vec, mu.vec,  ylim=c(0, 0.05), xlim=c(0, 0.2), 
     ylab=expression(mu[p]),
     xlab=expression(sigma[p]), type="n", cex.lab=1.5)      
for (i in 1:length(long.only)) {   
   z.vec = c(x.msft[i], x.nord[i], x.sbux[i])   
   mu.p = crossprod(z.vec,mu.vec)   
   sig.p = sqrt(t(z.vec)%*%sigma.mat%*%z.vec)   
   points(sig.p, mu.p, pch=16, col="grey", cex=1.5) 
} 
points(sd.vec, mu.vec, pch=16, col="black", cex=2.5, cex.lab=1.75) 
text(sd.vec, mu.vec, labels=asset.names, pos=4, cex = cex.val)

# ---- 13.4 Quadratic Programming Problems
library(quadprog)
args(solve.QP)

# ---- 13.4.1 No short sales global minimum variance portfolio
library(IntroCompFinR)
gmin.port = globalMin.portfolio(mu.vec, sigma.mat) 
gmin.port

# ---- 13.4.1 No short sales global minimum variance portfolio
D.mat = 2*sigma.mat 
d.vec = rep(0, 3) 
A.mat = cbind(rep(1,3), diag(3)) 
b.vec = c(1, rep(0,3))
D.mat

# ---- 13.4.1 No short sales global minimum variance portfolio
d.vec

# ---- 13.4.1 No short sales global minimum variance portfolio
t(A.mat)

# ---- 13.4.1 No short sales global minimum variance portfolio
b.vec

# ---- 13.4.1 No short sales global minimum variance portfolio
qp.out = solve.QP(Dmat=D.mat, dvec=d.vec,                   
                  Amat=A.mat, bvec=b.vec, meq=1) 
class(qp.out)

# ---- 13.4.1 No short sales global minimum variance portfolio
names(qp.out)

# ---- 13.4.1 No short sales global minimum variance portfolio
qp.out

# ---- 13.4.1 No short sales global minimum variance portfolio
gmin.port = globalMin.portfolio(mu.vec, sigma.mat,                                 
                                shorts=FALSE)
gmin.port

# ---- 13.4.2 No short sales minimum variance portfolio with target expected return
eMsft.port = efficient.portfolio(mu.vec, sigma.mat, 
                                 target.return = mu.vec["MSFT"])
eMsft.port

# ---- 13.4.2 No short sales minimum variance portfolio with target expected return
D.mat = 2*sigma.mat 
d.vec = rep(0, 3) 
A.mat = cbind(mu.vec, rep(1,3), diag(3)) 
b.vec = c(mu.vec["MSFT"], 1, rep(0,3))
t(A.mat)

# ---- 13.4.2 No short sales minimum variance portfolio with target expected return
b.vec

# ---- 13.4.2 No short sales minimum variance portfolio with target expected return
qp.out = solve.QP(Dmat=D.mat, dvec=d.vec,                   
                  Amat=A.mat, bvec=b.vec, meq=2) 
names(qp.out$solution) = names(mu.vec)
round(qp.out$solution, digits=3)

# ---- 13.4.2 No short sales minimum variance portfolio with target expected return
sqrt(qp.out$value)

# ---- 13.4.2 No short sales minimum variance portfolio with target expected return
eMsft.port$sd

# ---- 13.4.2 No short sales minimum variance portfolio with target expected return
efficient.portfolio(mu.vec, sigma.mat, 
                    target.return = mu.vec["MSFT"], shorts = FALSE)

# ---- 13.4.2 No short sales minimum variance portfolio with target expected return
# efficient.portfolio(mu.vec, sigma.mat, 
#                     target.return = mu.vec["MSFT"]+0.01, 
#                     shorts = FALSE) 
# uncomment this line to see the results

# ---- 13.4.2 No short sales minimum variance portfolio with target expected return
ef = efficient.frontier(mu.vec, sigma.mat, alpha.min=0,                           
                         alpha.max=1, nport=10) 
ef$weights

# ---- 13.4.2 No short sales minimum variance portfolio with target expected return
ef.ns = efficient.frontier(mu.vec, sigma.mat, alpha.min=0,                           
                           alpha.max=1, nport=10, shorts=FALSE) 
ef.ns$weights

# ---- 13.4.3 No short sales tangency portfolio
r.f = 0.005 
tan.port = tangency.portfolio(mu.vec, sigma.mat, r.f) 
summary(tan.port, r.f)

# ---- 13.4.3 No short sales tangency portfolio
D.mat = 2*sigma.mat 
d.vec = rep(0, 3) 
A.mat = cbind(mu.vec - rep(1, 3)*r.f, diag(3)) 
b.vec = c(1, rep(0,3))

# ---- 13.4.3 No short sales tangency portfolio
qp.out = solve.QP(Dmat=D.mat, dvec=d.vec,                   
                  Amat=A.mat, bvec=b.vec, meq=1) 
x.ns = qp.out$solution 
names(x.ns) = names(mu.vec) 
round(x.ns, digits=3)

# ---- 13.4.3 No short sales tangency portfolio
t.ns = x.ns/sum(x.ns) 
round(t.ns, digits=3)

# ---- 13.4.3 No short sales tangency portfolio
b.vec = c(0.5, rep(0,3)) 
qp.out = solve.QP(Dmat=D.mat, dvec=d.vec,                   
                  Amat=A.mat, bvec=b.vec, meq=1) 
x.ns = qp.out$solution 
names(x.ns) = names(mu.vec) 
t.ns = x.ns/sum(x.ns) 
round(t.ns, digits=3)

# ---- 13.4.3 No short sales tangency portfolio
tan.port.ns = tangency.portfolio(mu.vec, sigma.mat, r.f, shorts=FALSE) 
summary(tan.port.ns, r.f)

# ---- 13.4.3 No short sales tangency portfolio
ef.ns = efficient.frontier(mu.vec, sigma.mat, alpha.min=0,
                            alpha.max=1, nport=10, shorts=FALSE) 
plot(ef.ns, plot.assets=TRUE, pch=16) 
points(tan.port.ns$sd, tan.port.ns$er, col="red", pch=16, cex=2) 
sr.tan.ns = (tan.port.ns$er - r.f)/tan.port.ns$sd 
abline(a=r.f, b=sr.tan.ns, col="green", lwd=2) 
text(tan.port$sd, tan.port$er, labels="Tangency", pos = 2)

# ---- 13.5 Application to Vanguard Mutual Funds
data(VanguardPrices) 
VanguardPrices = as.xts(VanguardPrices) 
VanguardRetS = na.omit(Return.calculate(VanguardPrices, method="simple")) 
smpl = "2010-1::2014-12" 
r.f = 0.001
muhat = 12*colMeans(VanguardRetS[smpl]) 
covhat = 12*cov(VanguardRetS[smpl])

# ---- 13.5 Application to Vanguard Mutual Funds
# unrestricted (short sales allowed) portfolios
gmin.port = globalMin.portfolio(muhat, covhat) 
tan.port = tangency.portfolio(muhat, covhat, r.f) 
ef = efficient.frontier(muhat, covhat, alpha.min=0,                                                   
                        alpha.max=1.5, nport=20)
# short sales restricted portfolios
gmin.port.ns = globalMin.portfolio(muhat, covhat, shorts=FALSE) 
tan.port.ns = tangency.portfolio(muhat, covhat, r.f, shorts=FALSE) 
ef.ns = efficient.frontier(muhat, covhat, alpha.min=0,                                                   
                           alpha.max=1, nport=20, shorts=FALSE)

# ---- 13.5 Application to Vanguard Mutual Funds
# short sales allowed
gmin.port

# ---- 13.5 Application to Vanguard Mutual Funds
# short sales restricted
gmin.port.ns

# ---- 13.5 Application to Vanguard Mutual Funds
# short sales allowed
summary(tan.port, r.f)

# ---- 13.5 Application to Vanguard Mutual Funds
# short sales restricted
summary(tan.port.ns, r.f)

# ---- 13.5 Application to Vanguard Mutual Funds
# unrestricted efficient frontiers 
plot(ef, plot.assets=TRUE, col="blue", pch=16) 
text(tan.port$sd, tan.port$er,labels = "tan", pos = 2) 
sr.tan = (tan.port$er - r.f)/tan.port$sd 
text(0, r.f, labels=expression(r[f]), pos = 4) 
abline(a=r.f, b=sr.tan, col="green", lwd=2) 
abline(h=0, v=0) 
# short sales restricted frontiers 
sr.tan.ns = (tan.port.ns$er - r.f)/tan.port.ns$sd
points(ef.ns$sd, ef.ns$er, type="b", pch=16, col="red") 
abline(a=r.f, b=sr.tan.ns, col="green", lwd=2) 
text(tan.port.ns$sd, tan.port.ns$er,labels = "tan (no shorts)", pos = 4)

# ---- 13.7 Problems: Portfolio Theory with Short Sales Constraints
library(IntroCompFinR)
library(corrplot)
library(PerformanceAnalytics)
library(xts)
options(digits = 3)
Sys.setenv(TZ="UTC")

# ---- 13.7 Problems: Portfolio Theory with Short Sales Constraints
data(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = merge(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = to.monthly(fiveStocks, OHLC=FALSE)

# ---- 13.7 Problems: Portfolio Theory with Short Sales Constraints
smpl = "2010::2014"
fiveStocksRet = na.omit(Return.calculate(fiveStocks, method = "simple"))
fiveStocksRet = fiveStocksRet[smpl]

# ---- 13.7 Problems: Portfolio Theory with Short Sales Constraints
head(fiveStocksRet, n=3)

# ---- 13.7 Problems: Portfolio Theory with Short Sales Constraints
tail(fiveStocksRet, n=3)

# ---- 13.8 Solutions to Selected Problems
library(IntroCompFinR)
library(corrplot)
library(PerformanceAnalytics)
library(xts)
library(boot)
options(digits = 3, width=70)
Sys.setenv(TZ="UTC")

# ---- 13.8 Solutions to Selected Problems
data(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = merge(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices)
fiveStocks = to.monthly(fiveStocks, OHLC=FALSE)

# ---- 13.8 Solutions to Selected Problems
smpl = "2010::2014"
fiveStocksRet = na.omit(Return.calculate(fiveStocks, method = "simple"))
fiveStocksRet = fiveStocksRet[smpl]

# ---- 13.8 Solutions to Selected Problems
head(fiveStocksRet, n=3)

# ---- 13.8 Solutions to Selected Problems
tail(fiveStocksRet, n=3)

# ---- 13.8 Solutions to Selected Problems
muhat.vals = apply(fiveStocksRet, 2, mean)
sigma2hat.vals = apply(fiveStocksRet, 2, var)
sigmahat.vals = apply(fiveStocksRet, 2, sd)
sigma.mat = var(fiveStocksRet)
cor.mat = cor(fiveStocksRet)
covhat.vals = sigma.mat[lower.tri(sigma.mat)]
rhohat.vals = cor.mat[lower.tri(cor.mat)]
names(covhat.vals) <- names(rhohat.vals) <- 
  c("AMZN,BA","AMZN,COST","AMZN,JWN", "AMZN,SBUX",
    "BA,COST", "BA,JWN", "BA,SBUX",
    "COST, JWN", "COST,SBUX",
    "JWN, SBUX")

# ---- 13.8 Solutions to Selected Problems
cbind(muhat.vals,sigmahat.vals)

# ---- 13.8 Solutions to Selected Problems
plot(sigmahat.vals, muhat.vals,  ylim=c(0, 0.03), xlim=c(0, 0.20), 
     ylab=expression(mu[p]), xlab=expression(sigma[p]), pch=16, 
     col="blue", cex=2, cex.lab=1.5)     
text(sigmahat.vals, muhat.vals, labels=colnames(fiveStocksRet), 
     pos=4, cex = 1)

# ---- 13.8 Solutions to Selected Problems
rf = 0.005
SRhat.vals = (muhat.vals - rf)/sigmahat.vals
SRhat.vals

# ---- 13.8 Solutions to Selected Problems
sharpeRatio.boot = function(x, idx, risk.free) {
  muhat = mean(x[idx])
  sigmahat = sd(x[idx])
  sharpeRatio = (muhat - risk.free)/sigmahat
  sharpeRatio
}

# ---- 13.8 Solutions to Selected Problems
sharpe.AMZN.boot = boot(fiveStocksRet[, "AMZN"], 
                         statistic=sharpeRatio.boot, R=999, risk.free=rf)
sharpe.AMZN.boot

# ---- 13.8 Solutions to Selected Problems
sharpe.BA.boot = boot(fiveStocksRet[, "BA"], 
                         statistic=sharpeRatio.boot, R=999, risk.free=rf)
sharpe.BA.boot

# ---- 13.8 Solutions to Selected Problems
sharpe.COST.boot = boot(fiveStocksRet[, "COST"], 
                         statistic=sharpeRatio.boot, R=999, risk.free=rf)
sharpe.COST.boot

# ---- 13.8 Solutions to Selected Problems
sharpe.JWN.boot = boot(fiveStocksRet[, "JWN"], 
                         statistic=sharpeRatio.boot, R=999, risk.free=rf)
sharpe.JWN.boot

# ---- 13.8 Solutions to Selected Problems
sharpe.SBUX.boot = boot(fiveStocksRet[, "SBUX"], 
                         statistic=sharpeRatio.boot, R=999, risk.free=rf)
sharpe.SBUX.boot

# ---- 13.8 Solutions to Selected Problems
gmin.port = globalMin.portfolio(muhat.vals, sigma.mat)
gmin.port

# ---- 13.8 Solutions to Selected Problems
plot(gmin.port, col="blue")

# ---- 13.8 Solutions to Selected Problems
plot(sigmahat.vals, muhat.vals,  ylim=c(0, 0.03), xlim=c(0, 0.20), 
     ylab=expression(mu[p]),
     xlab=expression(sigma[p]), pch=16, col="blue", cex=2, cex.lab=1.5)     
text(sigmahat.vals, muhat.vals, labels=colnames(fiveStocksRet), 
     pos=4, cex = 1)
points(gmin.port$sd, gmin.port$er, pch=16, col="green", cex=2)
text(gmin.port$sd, gmin.port$er, labels="GMIN", cex=1, pos=2)

# ---- 13.8 Solutions to Selected Problems
gmin.port.ns = globalMin.portfolio(muhat.vals, sigma.mat, shorts=FALSE)
gmin.port.ns

# ---- 13.8 Solutions to Selected Problems
mu.target = max(muhat.vals)
e1.port = efficient.portfolio(muhat.vals, sigma.mat, mu.target)
e1.port

# ---- 13.8 Solutions to Selected Problems
plot(e1.port, col="blue")

# ---- 13.8 Solutions to Selected Problems
gmin.port$weights%*%sigma.mat%*%e1.port$weights

# ---- 13.8 Solutions to Selected Problems
e1.port.ns = efficient.portfolio(muhat.vals, sigma.mat, mu.target, shorts=FALSE)
e1.port.ns

# ---- 13.8 Solutions to Selected Problems
e.frontier = efficient.frontier(muhat.vals, sigma.mat, alpha.min=-1, alpha.max=1)
summary(e.frontier)

# ---- 13.8 Solutions to Selected Problems
tan.port = tangency.portfolio(muhat.vals, sigma.mat, risk.free=rf)
summary(tan.port, risk.free = rf)

# ---- 13.8 Solutions to Selected Problems
plot(tan.port, col="blue")

# ---- 13.8 Solutions to Selected Problems
tan.port.ns = tangency.portfolio(muhat.vals, sigma.mat, risk.free=rf, shorts=FALSE)
summary(tan.port.ns, risk.free = rf)

# ---- 13.8 Solutions to Selected Problems
x.t = sigmahat.vals["SBUX"]/tan.port$sd
as.numeric(x.t)

# ---- 13.8 Solutions to Selected Problems
mu.p.SBUX = rf + x.t*(tan.port$er - rf)
mu.p.SBUX
