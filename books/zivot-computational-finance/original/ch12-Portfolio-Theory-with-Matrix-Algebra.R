# ---- 12 Portfolio Theory with Matrix Algebra
suppressPackageStartupMessages(library(corrplot))
suppressPackageStartupMessages(library(IntroCompFinR))
suppressPackageStartupMessages(library(PerformanceAnalytics))
options(digits=3)

# ---- 12.1.1 Portfolio return and risk characteristics using matrix notation
asset.names <- c("MSFT", "NORD", "SBUX")
mu.vec = c(0.0427, 0.0015, 0.0285)
names(mu.vec) = asset.names
sigma.mat = matrix(c(0.0100, 0.0018, 0.0011,
           0.0018, 0.0109, 0.0026,
           0.0011, 0.0026, 0.0199),
         nrow=3, ncol=3)
dimnames(sigma.mat) = list(asset.names, asset.names)
r.f=0.005

# ---- 12.1.1 Portfolio return and risk characteristics using matrix notation
sd.vec = sqrt(diag(sigma.mat)) 
cex.val = 1.5
plot(sd.vec, mu.vec,  ylim=c(0, 0.06), xlim=c(0, 0.20), 
     ylab=expression(mu[p]), xlab=expression(sigma[p]), 
     pch=16, col="blue", cex=cex.val, cex.lab=1.5)      
text(sd.vec, mu.vec, labels=asset.names, pos=4, cex = cex.val) 
text(0, r.f, labels=expression(r[f]), pos=4, cex = cex.val)

# ---- 12.1.1 Portfolio return and risk characteristics using matrix notation
x.vec = rep(1,3)/3
names(x.vec) = asset.names
sum(x.vec)

# ---- 12.1.1 Portfolio return and risk characteristics using matrix notation
mu.p.x = crossprod(x.vec,mu.vec)
sig2.p.x = t(x.vec)%*%sigma.mat%*%x.vec
sig.p.x = sqrt(sig2.p.x)
mu.p.x

# ---- 12.1.1 Portfolio return and risk characteristics using matrix notation
sig.p.x

# ---- 12.1.1 Portfolio return and risk characteristics using matrix notation
y.vec = c(0.8, 0.4, -0.2) 
names(y.vec) = asset.names 
mu.p.y = crossprod(y.vec,mu.vec) 
sig2.p.y = t(y.vec)%*%sigma.mat%*%y.vec 
sig.p.y = sqrt(sig2.p.y)
mu.p.y

# ---- 12.1.1 Portfolio return and risk characteristics using matrix notation
sig.p.y

# ---- 12.1.1 Portfolio return and risk characteristics using matrix notation
sig.xy = t(x.vec)%*%sigma.mat%*%y.vec
rho.xy = sig.xy/(sig.p.x*sig.p.y)
sig.xy

# ---- 12.1.1 Portfolio return and risk characteristics using matrix notation
rho.xy

# ---- 12.1.1 Portfolio return and risk characteristics using matrix notation
set.seed(123) 
x.msft = runif(200, min=-1.5, max=1.5) 
x.nord = runif(200, min=-1.5, max=1.5) 
x.sbux = 1 - x.msft - x.nord 
head(cbind(x.msft, x.nord, x.sbux))

# ---- 12.2 Determining the Global Minimum Variance Portfolio Using Matrix Algebra
top.mat = cbind(2*sigma.mat, rep(1, 3))
bot.vec = c(rep(1, 3), 0)
Am.mat = rbind(top.mat, bot.vec)
b.vec = c(rep(0, 3), 1)
z.m.mat = solve(Am.mat)%*%b.vec
m.vec = z.m.mat[1:3,1]
m.vec

# ---- 12.2 Determining the Global Minimum Variance Portfolio Using Matrix Algebra
mu.gmin = as.numeric(crossprod(m.vec, mu.vec))
mu.gmin

# ---- 12.2 Determining the Global Minimum Variance Portfolio Using Matrix Algebra
sig2.gmin = as.numeric(t(m.vec)%*%sigma.mat%*%m.vec)
sig.gmin = sqrt(sig2.gmin)
c(sig2.gmin, sig.gmin)

# ---- 12.2.1 Alternative derivation of global minimum variance portfolio
one.vec = rep(1, 3)
sigma.inv.mat = solve(sigma.mat)
top.mat = sigma.inv.mat%*%one.vec
bot.val = as.numeric((t(one.vec)%*%sigma.inv.mat%*%one.vec))
m.mat = top.mat/bot.val
m.mat[,1]

# ---- 12.3 Determining Mean-Variance Efficient Portfolios Using Matrix Algebra
top.mat = cbind(2*sigma.mat, mu.vec, rep(1, 3))
mid.vec = c(mu.vec, 0, 0)
bot.vec = c(rep(1, 3), 0, 0)
Ax.mat = rbind(top.mat, mid.vec, bot.vec)
bmsft.vec = c(rep(0, 3), mu.vec["MSFT"], 1)

# ---- 12.3 Determining Mean-Variance Efficient Portfolios Using Matrix Algebra
z.mat = solve(Ax.mat)%*%bmsft.vec
x.vec = z.mat[1:3,]
x.vec

# ---- 12.3 Determining Mean-Variance Efficient Portfolios Using Matrix Algebra
mu.px = as.numeric(crossprod(x.vec, mu.vec))
mu.px

# ---- 12.3 Determining Mean-Variance Efficient Portfolios Using Matrix Algebra
sig2.px = as.numeric(t(x.vec)%*%sigma.mat%*%x.vec)
sig.px = sqrt(sig2.px)
c(sig2.px, sig.px)

# ---- 12.3 Determining Mean-Variance Efficient Portfolios Using Matrix Algebra
bsbux.vec = c(rep(0, 3), mu.vec["SBUX"], 1)
z.mat = solve(Ax.mat)%*%bsbux.vec
y.vec = z.mat[1:3,]
y.vec

# ---- 12.3 Determining Mean-Variance Efficient Portfolios Using Matrix Algebra
mu.py = as.numeric(crossprod(y.vec, mu.vec))
sig2.py = as.numeric(t(y.vec)%*%sigma.mat%*%y.vec)
sig.py = sqrt(sig2.py)
c(mu.py,sig.py)

# ---- 12.3 Determining Mean-Variance Efficient Portfolios Using Matrix Algebra
sigma.xy = as.numeric(t(x.vec)%*%sigma.mat%*%y.vec)
rho.xy = sigma.xy/(sig.px*sig.py)
c(sigma.xy, rho.xy)

# ---- 12.3.1 Alternative derivation of an efficient portfolio
M.mat = cbind(mu.vec, one.vec)
B.mat = t(M.mat)%*%solve(sigma.mat)%*%M.mat
mu.tilde.msft = c(mu.vec["MSFT"], 1)
x.vec.2 = solve(sigma.mat)%*%M.mat%*%solve(B.mat)%*%mu.tilde.msft
t(x.vec.2)

# ---- 12.4 Computing the Mean-Variance Efficient Frontier
a = 0.5
z.vec = a*x.vec + (1-a)*y.vec
z.vec

# ---- 12.4 Computing the Mean-Variance Efficient Frontier
mu.pz = as.numeric(crossprod(z.vec, mu.vec))
sig2.pz = as.numeric(t(z.vec)%*%sigma.mat%*%z.vec)
sig.pz = sqrt(sig2.pz)
c(mu.pz, sig.pz)

# ---- 12.4 Computing the Mean-Variance Efficient Frontier
mu.pz = a*mu.px + (1-a)*mu.py
sig.xy = as.numeric(t(x.vec)%*%sigma.mat%*%y.vec)
sig2.pz = a^2 * sig2.px + (1-a)^2 * sig2.py + 2*a*(1-a)*sig.xy
sig.pz = sqrt(sig2.pz)          
c(mu.pz, sig.pz)

# ---- 12.4 Computing the Mean-Variance Efficient Frontier
# compute alpha 
a.05 = (0.05 - mu.py)/(mu.px - mu.py) 
a.05

# ---- 12.4 Computing the Mean-Variance Efficient Frontier
# compute weights 
z.05 = a.05*x.vec + (1 - a.05)*y.vec 
z.05

# ---- 12.4 Computing the Mean-Variance Efficient Frontier
# compute mean and volatility 
mu.pz.05 = as.numeric(crossprod(z.05,mu.vec))
sig.pz.05 = as.numeric(sqrt(t(z.05)%*%sigma.mat%*%z.05))
c(mu.pz.05,sig.pz.05)

# ---- 12.4 Computing the Mean-Variance Efficient Frontier
# compute alpha 
a.nord = (mu.vec["NORD"] - mu.py)/(mu.px - mu.py) 
a.nord

# ---- 12.4 Computing the Mean-Variance Efficient Frontier
# compute weights 
z.nord = a.nord*x.vec + (1 - a.nord)*y.vec 
z.nord

# ---- 12.4 Computing the Mean-Variance Efficient Frontier
# compute mean and volatility 
mu.pz.nord = as.numeric(crossprod(z.nord,mu.vec)) 
sig.pz.nord = as.numeric(sqrt(t(z.nord)%*%sigma.mat%*%z.nord))         
c(mu.pz.nord,sig.pz.nord)

# ---- 12.4.1 Algorithm for computing efficient frontier
a = seq(from=0, to=1, by=0.1) 
n.a = length(a) 
z.mat = matrix(0, n.a, 3) 
colnames(z.mat) = names(mu.vec) 
mu.z = rep(0, n.a) 
sig2.z = rep(0, n.a) 
sig.mx = t(m.vec)%*%sigma.mat%*%x.vec 
for (i in 1:n.a) {   
   z.mat[i, ] = a[i]*x.vec + (1-a[i])*m.vec   
   mu.z[i] = a[i]*mu.px + (1-a[i])*mu.gmin   
   sig2.z[i] = a[i]^2 * sig2.px + (1-a[i])^2 * sig2.gmin + 
      2*a[i]*(1-a[i])*sig.mx 
}

# ---- 12.4.1 Algorithm for computing efficient frontier
plot(sqrt(sig2.z), mu.z, type="b", ylim=c(0, 0.06), xlim=c(0, 0.16), 
     pch=16, col="green", cex = cex.val, ylab=expression(mu[p]), 
     xlab=expression(sigma[p]),cex.lab=1.5)
points(sd.vec, mu.vec, pch=16, cex=2, lwd=2, col="blue")
points(sig.gmin, mu.gmin, pch=16, col="green", cex=2)
points(sig.px, mu.px, pch=16, col="green", cex=2)
text(sig.gmin, mu.gmin, labels="GLOBAL MIN", pos=2, cex = cex.val)
text(sd.vec, mu.vec, labels=asset.names, pos=4, cex = cex.val)
text(sig.px, mu.px, labels="E1", pos=2, cex = cex.val)

# ---- 12.4.1 Algorithm for computing efficient frontier
chart.StackedBar(z.mat, xaxis.labels=round(sqrt(sig2.z),digits=3), 
                 legend.loc="upper",                   
                 colorset=rainbow8equal[1:3], ylab="Weights")

# ---- 12.5.1 Computing the tangency portfolio using matrix algebra
mu.t = as.numeric(crossprod(t.vec, mu.vec))
mu.t

# ---- 12.5.1 Computing the tangency portfolio using matrix algebra
sig2.t = as.numeric(t(t.vec)%*%sigma.mat%*%t.vec)
sig.t = sqrt(sig2.t)
c(sig2.t, sig.t)

# ---- 12.5.1 Computing the tangency portfolio using matrix algebra
SR.t = (mu.t - r.f)/sig.t 
SR.t

# ---- 12.5.3 Mutual fund separation theorem again
ans = c(t.vec, mu.t, sig.t)
names(ans)[4:5] = c("mu.t", "sigma.t")
ans

# ---- 12.5.3 Mutual fund separation theorem again
x.t.02 = 0.02/sig.t
c(x.t.02, 1-x.t.02)

# ---- 12.5.3 Mutual fund separation theorem again
x.t.02*t.vec

# ---- 12.5.3 Mutual fund separation theorem again
mu.t.02 = x.t.02*mu.t + (1-x.t.02)*r.f
sig.t.02 = x.t.02*sig.t
c(mu.t.02, sig.t.02)

# ---- 12.5.3 Mutual fund separation theorem again
x.t.07 = (0.07 - r.f)/(mu.t - r.f)
c(x.t.07, 1-x.t.07)

# ---- 12.5.3 Mutual fund separation theorem again
x.t.07*t.vec

# ---- 12.5.3 Mutual fund separation theorem again
mu.t.07 = x.t.07*mu.t + (1-x.t.07)*r.f
sig.t.07 = x.t.07*sig.t
c(mu.t.07, sig.t.07)

# ---- 12.6 Computational Problems with Very Large Portfolios
library(IntroCompFinR)
data(VanguardPrices)
colnames(VanguardPrices)

# ---- 12.6 Computational Problems with Very Large Portfolios
range(index(VanguardPrices))

# ---- 12.6 Computational Problems with Very Large Portfolios
VanguardRetS = na.omit(Return.calculate(VanguardPrices, 
                                        method="simple")) 
covhat = cov(VanguardRetS[1:5, ])

# ---- 12.6 Computational Problems with Very Large Portfolios
# chol(covhat) # uncomment this one to see the result

# ---- 12.6 Computational Problems with Very Large Portfolios
# solve(covhat) # uncomment this one to see the result

# ---- 12.7 Portfolio Analysis Functions in R
asset.names <- c("MSFT", "NORD", "SBUX")
mu.vec = c(0.0427, 0.0015, 0.0285)
sigma.mat = matrix(c(0.0100, 0.0018, 0.0011,
           0.0018, 0.0109, 0.0026,
           0.0011, 0.0026, 0.0199),
         nrow=3, ncol=3)
r.f=0.005
mu.vec

# ---- 12.7 Portfolio Analysis Functions in R
sigma.mat

# ---- 12.7 Portfolio Analysis Functions in R
r.f

# ---- 12.7 Portfolio Analysis Functions in R
library(IntroCompFinR)
ew = rep(1,3)/3
asset.names <- c("MSFT", "NORD", "SBUX")
mu.vec = c(0.0427, 0.0015, 0.0285)
sigma.mat = matrix(c(0.0100, 0.0018, 0.0011,
           0.0018, 0.0109, 0.0026,
           0.0011, 0.0026, 0.0199),
         nrow=3, ncol=3)
r.f=0.005
equalWeight.portfolio = getPortfolio(er=mu.vec,cov.mat=sigma.mat,weights=ew)
class(equalWeight.portfolio)

# ---- 12.7 Portfolio Analysis Functions in R
names(equalWeight.portfolio)

# ---- 12.7 Portfolio Analysis Functions in R
equalWeight.portfolio

# ---- 12.7 Portfolio Analysis Functions in R
plot(equalWeight.portfolio, col="cornflowerblue")

# ---- 12.7 Portfolio Analysis Functions in R
gmin.port = globalMin.portfolio(mu.vec, sigma.mat)
class(gmin.port)

# ---- 12.7 Portfolio Analysis Functions in R
gmin.port

# ---- 12.7 Portfolio Analysis Functions in R
target.return = mu.vec[1]
e.port.msft = efficient.portfolio(mu.vec, sigma.mat, target.return)
class(e.port.msft)

# ---- 12.7 Portfolio Analysis Functions in R
e.port.msft

# ---- 12.7 Portfolio Analysis Functions in R
tan.port = tangency.portfolio(mu.vec, sigma.mat, r.f)
class(tan.port)

# ---- 12.7 Portfolio Analysis Functions in R
tan.port

# ---- 12.7 Portfolio Analysis Functions in R
ef = efficient.frontier(mu.vec, sigma.mat, alpha.min=-0.5, 
                        alpha.max=2, nport=20)
attributes(ef)

# ---- 12.7 Portfolio Analysis Functions in R
ef

# ---- 12.7 Portfolio Analysis Functions in R
plot(ef)

# ---- 12.7 Portfolio Analysis Functions in R
plot(ef, plot.assets=T, col="blue", pch=16) 
points(gmin.port$sd, gmin.port$er, col="green", pch=16, cex=2) 
text(gmin.port$sd, gmin.port$er, labels = "Global min", pos = 4) 
points(tan.port$sd, tan.port$er, col="red", pch=16, cex=2) 
text(tan.port$sd, tan.port$er, labels = "Tangency", pos = 3) 
sr.tan = (tan.port$er - r.f)/tan.port$sd 
abline(a=r.f, b=sr.tan, col="green", lwd=2)

# ---- 12.8 Application to Vanguard Mutual Fund
data(VanguardPrices) 
VanguardPrices = as.xts(VanguardPrices) 
colnames(VanguardPrices)

# ---- 12.8 Application to Vanguard Mutual Fund
range(index(VanguardPrices))

# ---- 12.8 Application to Vanguard Mutual Fund
library(IntroCompFinR)
VanguardRetS = na.omit(Return.calculate(VanguardPrices, 
                                        method="simple")) 
smpl = "2010-1::2014-12"
muhat = 12*colMeans(VanguardRetS[smpl]) 
covhat = 12*cov(VanguardRetS[smpl])

# ---- 12.8 Application to Vanguard Mutual Fund
VanguardRetS = na.omit(Return.calculate(VanguardPrices, 
                                        method="simple")) 
smpl = "2010-1::2014-12"
muhat = 12*colMeans(VanguardRetS[smpl]) 
covhat = 12*cov(VanguardRetS[smpl])
sqrt(diag(covhat))

# ---- 12.8 Application to Vanguard Mutual Fund
r.f = 0.001 
(muhat - r.f)/sqrt(diag(covhat))

# ---- 12.8 Application to Vanguard Mutual Fund
library(corrplot) 
corrplot.mixed(cov2cor(covhat), upper = "ellipse")

# ---- 12.8 Application to Vanguard Mutual Fund
VanguardRetS = na.omit(Return.calculate(VanguardPrices, 
                                        method="simple")) 
smpl = "2010-1::2014-12"
muhat = 12*colMeans(VanguardRetS[smpl]) 
covhat = 12*cov(VanguardRetS[smpl])
sqrt(diag(covhat))

# ---- 12.8 Application to Vanguard Mutual Fund
gmin.port = globalMin.portfolio(muhat, covhat)
tan.port = tangency.portfolio(muhat, covhat, r.f)
ef = efficient.frontier(muhat, covhat, alpha.min=-0.5,                          
                        alpha.max=1.5, nport=20)

# ---- 12.8 Application to Vanguard Mutual Fund
gmin.port

# ---- 12.8 Application to Vanguard Mutual Fund
tan.port

# ---- 12.8 Application to Vanguard Mutual Fund
plot(ef, plot.assets=TRUE, col="blue", pch=16) 
text(gmin.port$sd, gmin.port$er,labels = "gmin", pos = 2) 
text(tan.port$sd, tan.port$er,labels = "tan", pos = 3) 
sr.tan = (tan.port$er - r.f)/tan.port$sd 
text(0, r.f, labels=expression(r[f]), pos = 4)
abline(a=r.f, b=sr.tan, col="green", lwd=2) 
abline(h=0, v=0)

# ---- 12.8 Application to Vanguard Mutual Fund
ef$weights
