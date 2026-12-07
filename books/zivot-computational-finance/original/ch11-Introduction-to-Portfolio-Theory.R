# ---- 11.2 Portfolios of Two Risky Assets
mu.A = 0.175
sig.A = 0.258
sig2.A = sig.A^2
mu.B = 0.055
sig.B = 0.115
sig2.B = sig.B^2
rho.AB = -0.164
sig.AB = rho.AB*sig.A*sig.B
data.tbl = data.frame(t(c(mu.A, mu.B, sig2.A, sig2.B, sig.A, sig.B, sig.AB, rho.AB)))
col.names = c("$\\mu_{A}$","$\\mu_{B}$","$\\sigma^{2}_{A}$","$\\sigma^{2}_{B}$",
              "$\\sigma_{A}$","$\\sigma_{B}$","$\\sigma_{AB}$","$\\rho_{AB}$")
kbl(data.tbl, col.names=col.names, caption = "Example data for two asset portfolio",
    label = "TableExampleData") %>%
   kable_styling(full_width=FALSE)

# ---- 11.2.1 The Portfolio Problem
x.A = 0.5
x.B = 0.5
mu.p1 = x.A*mu.A + x.B*mu.B
sig2.p1 = x.A^2 * sig2.A + x.B^2 * sig2.B + 2*x.A*x.B*sig.AB
sig.p1 = sqrt(sig2.p1)
data.tbl = t(c(mu.p1, sig.p1, 0.5*sig.A+0.5*sig.B))
col.names = c("$\\mu_{p_{1}}$", "$\\sigma_{p_{1}}$", "$0.5\\sigma_{A}+0.5\\sigma_{B}$")
kbl(data.tbl, col.names=col.names) %>%
   kable_styling(full_width=FALSE)

# ---- 11.2.1 The Portfolio Problem
x.A = 1.5
x.B = -0.5
mu.p2 = x.A*mu.A + x.B*mu.B
sig2.p2 = x.A^2 * sig2.A + x.B^2 * sig2.B + 2*x.A*x.B*sig.AB
sig.p2 = sqrt(sig2.p2)
data.tbl = t(c(mu.p2, sig.p2, 1.5*sig.A-0.5*sig.B))
col.names = c("$\\mu_{p_{2}}$", "$\\sigma_{p_{2}}$", "$1.5\\sigma_{A}-0.5\\sigma_{B}$")
kbl(data.tbl, col.names=col.names) %>%
   kable_styling(full_width=FALSE)

# ---- 11.2.2 Portfolio Value-at-Risk
w0 = 100000
VaR.A = -(mu.A + sig.A*qnorm(0.05))*w0
VaR.B = -(mu.B + sig.B*qnorm(0.05))*w0
VaR.p1 = -(mu.p1 + sig.p1*qnorm(0.05))*w0
VaR.p2 = -(mu.p2 + sig.p2*qnorm(0.05))*w0
data.tbl = t(c(VaR.A,VaR.B,VaR.p1,VaR.p2))
col.names = c("$VaR_{A,0.05}$", "$VaR_{B,0.05}$", "$VaR_{p_{1},0.05}$",
              "$VaR_{p_{2},0.05}$")
kbl(data.tbl, col.names=col.names) %>%
   kable_styling(full_width=FALSE)

# ---- 11.2.2 Portfolio Value-at-Risk
data.tbl = t(c(0.5*VaR.A+0.5*VaR.B,1.5*VaR.A-0.5*VaR.B))
col.names = c("$0.5VaR_{A,0.05}+0.5VaR_{B,0.05}$",
              "$1.5VaR_{A,0.05}-0.5VaR_{B,0.05}$")
kbl(data.tbl, col.names=col.names) %>%
   kable_styling(full_width=FALSE)

# ---- 11.2.2 Portfolio Value-at-Risk
normalVaR = function(mu, sigma, w0, alpha = 0.05, invert=TRUE) {
## compute normal VaR for collection of assets given mean and sd vector
## inputs:
## mu         n x 1 vector of expected returns
## sigma      n x 1 vector of standard deviations
## w0         scalar initial investment in $
## alpha      scalar tail probability
## invert     logical. If TRUE report VaR as positive number
## output:
## VaR        n x 1 vector of left tail return quantiles
  if ( length(mu) != length(sigma) )
    stop("mu and sigma must have same number of elements")
  if ( alpha < 0 || alpha > 1)
    stop("alpha must be between 0 and 1")
  VaR = w0*(mu + sigma*qnorm(alpha))
  if (invert) {
    VaR = -VaR
  }
  return(VaR)
}

# ---- 11.2.2 Portfolio Value-at-Risk
normalVaR(mu=c(mu.A, mu.B, mu.p1),
          sigma=c(sig.A, sig.B, sig.p1),
          w0=100000, alpha=0.05)

# ---- 11.2.3 The set of feasible portfolios
x.A = seq(from=-0.4, to=1.4, by=0.1)
x.B = 1 - x.A
mu.p = x.A*mu.A + x.B*mu.B
sig2.p = x.A^2 * sig2.A + x.B^2 * sig2.B + 2*x.A*x.B*sig.AB
sig.p = sqrt(sig2.p)
port.names = paste("portfolio", 1:length(x.A), sep=" ")
data.tbl = as.data.frame(cbind(x.A, x.B, mu.p, sig.p))
rownames(data.tbl) = port.names
col.names = c("$x_{A}$","$x_{B}$", "$\\mu_{p}$", "$\\sigma_{p}$" )
kbl(data.tbl, col.names=col.names) %>%
   kable_styling(full_width=FALSE)

# ---- 11.2.3 The set of feasible portfolios
cex.val = 1.5
plot(sig.p, mu.p, type="b", pch=16, cex=cex.val,
     ylim=c(0, max(mu.p)), xlim=c(0, max(sig.p)), 
     xlab=expression(sigma[p]), ylab=expression(mu[p]),
     cex.lab=1.5, col=c(rep("blue", 4), rep("black", 2),
                        "green", rep("black", 8), rep("blue", 4)))
text(x=sig.A, y=mu.A, labels="Asset A", pos=4)
text(x=sig.B, y=mu.B, labels="Asset B", pos=4)

# ---- 11.2.4 Computing the global minimum variance portfolio
xA.min = (sig2.B - sig.AB)/(sig2.A + sig2.B - 2*sig.AB)
xB.min = 1 - xA.min
mu.p.min = xA.min*mu.A + xB.min*mu.B
sig2.p.min = xA.min^2 * sig2.A + xB.min^2 * sig2.B + 2*xA.min*xB.min*sig.AB
sig.p.min = sqrt(sig2.p.min)
data.tbl = as.data.frame(t(c(xA.min, xB.min, mu.p.min, sig.p.min)))
col.names = c("$x_{A}^{\\min}$","$x_{B}^{\\min}$", "$\\mu_{p}^{\\min}$", 
              "$\\sigma_{p}^{\\min}$" )
kbl(data.tbl, col.names=col.names) %>%
   kable_styling(full_width=FALSE)

# ---- 11.4.1 Portfolios with one risky asset and one risk-free asset
r.f = 0.03
x.A = seq(from=0, to=1.4, by=0.1)
mu.p.A = r.f + x.A*(mu.A - r.f)
sig.p.A = x.A*sig.A
x.B = seq(from=0, to=1.4, by=0.1)
mu.p.B = r.f + x.B*(mu.B - r.f)
sig.p.B = x.B*sig.B

# ---- 11.5.1 Solving for the Tangency Portfolio
# compute portfolio weights
top = (mu.A - r.f)*sig2.B - (mu.B - r.f)*sig.AB
bot = (mu.A - r.f)*sig2.B + (mu.B - r.f)*sig2.A - (mu.A - r.f + mu.B - r.f)*sig.AB
x.A.tan = top/bot
x.B.tan = 1 - x.A.tan
mu.p.tan = x.A.tan*mu.A + x.B.tan*mu.B
sig2.p.tan = x.A.tan^2 * sig2.A + x.B.tan^2 * sig2.B + 2*x.A.tan*x.B.tan*sig.AB
sig.p.tan = sqrt(sig2.p.tan)
SR.tan = (mu.p.tan - r.f)/sig.p.tan
data.tbl = as.data.frame(t(c(x.A.tan,x.B.tan,c(mu.p.tan,sig.p.tan,SR.tan))))
col.names = c("$x_{A}^{tan}$","$x_{B}^{tan}$", "$\\mu_{tan}$", 
              "$\\sigma_{tan}$","$\\mathrm{SR}_{tan}$" )
kbl(data.tbl, col.names=col.names) %>%
   kable_styling(full_width=FALSE)

# ---- 11.6 Application to Real World Portfolios
library(IntroCompFinR)
library(PerformanceAnalytics)
data(VanguardPrices) 
VanguardPrices = as.xts(VanguardPrices) 
stockBondPrices = VanguardPrices[, c("vfinx", "vbltx")] 
stockBondRetS = na.omit(Return.calculate(stockBondPrices, method="simple")) 
head(stockBondRetS, n=3)

# ---- 11.6 Application to Real World Portfolios
# Define sub-periods
smpl1 = "1995-1::2000-1" 
smpl2 = "2000-1::2005-1" 
smpl3 = "2005-1::2010-1" 
smpl4 = "2010-1::2014-12" 
# Monthly risk-free rates for sub-periods 
r.f = c(0.05, 0.025, 0.001, 0.001)/12

# ---- 11.6 Application to Real World Portfolios
par(mfrow=c(2,2)) 
chart.CumReturns(stockBondRetS[smpl1], main="", wealth.index = TRUE, 
                 legend.loc = "topleft") 
chart.CumReturns(stockBondRetS[smpl2], main="", wealth.index = TRUE) 
chart.CumReturns(stockBondRetS[smpl3], main="", wealth.index = TRUE) 
chart.CumReturns(stockBondRetS[smpl4], main="", wealth.index = TRUE)

# ---- 11.6 Application to Real World Portfolios
# smpl1 = "1995-1::2000-1"
table.AnnualizedReturns(stockBondRetS[smpl1], Rf = r.f[1], geometric = FALSE)

# ---- 11.6 Application to Real World Portfolios
# smpl2 = "2000-1::2005-1"
table.AnnualizedReturns(stockBondRetS[smpl2], Rf = r.f[2], geometric = FALSE)

# ---- 11.6 Application to Real World Portfolios
# smpl3 = "2005-1::2010-1" 
table.AnnualizedReturns(stockBondRetS[smpl3], Rf = r.f[3], geometric = FALSE)

# ---- 11.6 Application to Real World Portfolios
# smpl4 = "2010-1::2014-12" 
table.AnnualizedReturns(stockBondRetS[smpl4], Rf = r.f[4], geometric = FALSE)

# ---- 11.6 Application to Real World Portfolios
# smpl1 = "1995-1::2000-1"
cor(stockBondRetS[smpl1])[1,2]

# ---- 11.6 Application to Real World Portfolios
# smpl2 = "2000-1::2005-1"
cor(stockBondRetS[smpl2])[1,2]

# ---- 11.6 Application to Real World Portfolios
# smpl3 = "2005-1::2010-1" 
cor(stockBondRetS[smpl3])[1,2]

# ---- 11.6 Application to Real World Portfolios
# smpl4 = "2010-1::2014-12" 
cor(stockBondRetS[smpl4])[1,2]
