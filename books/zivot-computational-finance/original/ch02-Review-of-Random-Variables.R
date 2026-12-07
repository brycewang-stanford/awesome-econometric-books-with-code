# ---- 2.1.1 Discrete random variables
r.msft = c(-0.3, 0, 0.1, 0.2, 0.5)
prob.vals = c(0.05, 0.20, 0.50, 0.20, 0.05)
plot(r.msft, prob.vals, type="h", lwd=4, xlab="annual return", 
     ylab="probability", xaxt="n")
points(r.msft, prob.vals, pch=16, cex=2, col="blue")
axis(1, at=r.msft)

# ---- 2.1.5.1 Finding areas under the standard normal curve
pnorm(-2)

# ---- 2.1.5.1 Finding areas under the standard normal curve
pnorm(2) - pnorm(-1)

# ---- 2.1.5.1 Finding areas under the standard normal curve
pnorm(1) - pnorm(-1)

# ---- 2.1.5.1 Finding areas under the standard normal curve
pnorm(2) - pnorm(-2)

# ---- 2.1.5.1 Finding areas under the standard normal curve
pnorm(3) - pnorm(-3)

# ---- 2.1.5.2 Plotting distributions
# plot pdf
x.vals = seq(-4, 4, length=150)
plot(x.vals, dnorm(x.vals), type="l", lwd=2, col="blue", 
     xlab="x", ylab="pdf")
# plot cdf
plot(x.vals, pnorm(x.vals), type="l", lwd=2, col="blue", 
     xlab="x", ylab="CDF")

# ---- 2.1.5.2 Plotting distributions
lb = -2
ub = 1
x.vals = seq(-4, 4, length=150)
d.vals = dnorm(x.vals)
# plot normal density
plot(x.vals, d.vals, type="l", xlab="x", ylab="pdf")
i = x.vals >= lb & x.vals <= ub
# add shaded region between -2 and 1
polygon(c(lb, x.vals[i], ub), c(0, d.vals[i], 0), col="red")

# ---- 2.1.6.4 The general normal distribution
mu.r = 0.01
sd.r = 0.1
x.vals = seq(-4, 4, length=150)*sd.r + mu.r
plot(x.vals, dnorm(x.vals, mean=mu.r, sd=sd.r), type="l", lwd=2, 
     col="blue", xlab="x", ylab="pdf")

# ---- 2.1.6.4 The general normal distribution
pnorm(-0.5, mean=0.01, sd=0.1)

# ---- 2.1.6.4 The general normal distribution
pnorm(0, mean=0.01, sd=0.1)

# ---- 2.1.6.4 The general normal distribution
1 - pnorm(0.5, mean=0.01, sd=0.1)

# ---- 2.1.6.4 The general normal distribution
1 - pnorm(1, mean=0.01, sd=0.1)

# ---- 2.1.6.4 The general normal distribution
a.vals = c(0.01, 0.05, 0.95, 0.99)
qnorm(a.vals, mean=0.01, sd=0.10)

# ---- 2.1.6.4 The general normal distribution
pnorm(-0.1, 0.02, 0.1)

# ---- 2.1.6.4 The general normal distribution
pnorm(-0.1, 0.01, 0.05)

# ---- 2.1.6.8 The Student’s t Distribution
v = c(1, 2, 5, 10, 60, 100, Inf)
qt(0.01, df=v)

# ---- 2.1.6.8 The Student’s t Distribution
pt(-3, df=v)

# ---- 2.1.8.1 Value-at-Risk calculations for continuously compounded returns
mu.R = 0.05
sd.R = 0.10
w0 = 10000
q.01.R = mu.R + sd.R*qnorm(0.01)
q.05.R = mu.R + sd.R*qnorm(0.05)
VaR.01 = -q.01.R*w0
VaR.05 = -q.05.R*w0
VaR.01

# ---- 2.1.8.1 Value-at-Risk calculations for continuously compounded returns
VaR.05

# ---- 2.1.8.1 Value-at-Risk calculations for continuously compounded returns
mu.r = 0.05
sd.r = 0.10
q.01.R = exp(mu.r + sd.r*qnorm(0.01)) - 1
q.05.R = exp(mu.r + sd.r*qnorm(0.05)) - 1
VaR.01 = -q.01.R*w0
VaR.05 = -q.05.R*w0
VaR.01

# ---- 2.1.8.1 Value-at-Risk calculations for continuously compounded returns
VaR.05

# ---- 2.2.2 Bivariate distributions for continuous random variables
library(mvtnorm)
pmvnorm(lower=c(-1, -1), upper=c(1, 1))

# ---- 2.2.5 Bivariate normal distributions
sigma = matrix(c(1, 0.5, 0.5, 1), 2, 2)

# ---- 2.2.5 Bivariate normal distributions
x = seq(-3, 3, length=25)
y = seq(-3, 3, length=25)

# ---- 2.2.5 Bivariate normal distributions
# function to evaluate bivariate normal pdf on grid
bv.norm <- function(x, y, sigma) {
  z = cbind(x,y)
  return(dmvnorm(z, sigma=sigma))
}
# use outer function to evaluate pdf on 2D grid of x-y values
fxy = outer(x, y, bv.norm, sigma)

# ---- 2.2.5 Bivariate normal distributions
persp(x, y, fxy, theta=60, phi=30, expand=0.5, ticktype="detailed", 
      zlab="f(x,y)",col="grey")

# ---- 2.6 Solutions to Selected Problems
# X ~ N(0.05, (0.10)^2)
mu.x = 0.05
sigma.x = 0.10

# ---- 2.6 Solutions to Selected Problems
1 - pnorm(0.10, mu.x, sigma.x)

# ---- 2.6 Solutions to Selected Problems
pnorm(-0.10, mu.x, sigma.x)

# ---- 2.6 Solutions to Selected Problems
pnorm(0.15, mu.x, sigma.x) - pnorm(-0.05, mu.x, sigma.x)

# ---- 2.6 Solutions to Selected Problems
qnorm(c(0.01,0.05,0.95,0.99), mu.x, sigma.x)

# ---- 2.6 Solutions to Selected Problems
# X ~ N(0.05, (0.10)^2), Y ~ N(0.025, (0.05)^2)
mu.x = 0.05
sigma.x = 0.10
mu.y = 0.025
sigma.y = 0.05

# ---- 2.6 Solutions to Selected Problems
x.vals = seq(-0.25, 0.35, length=100)
plot(x.vals, dnorm(x.vals, mu.x, sigma.x), type="l", col="blue", 
     lwd=2, ylim=c(0,10))
segments(x0=mu.x, y0=0, x1=mu.x, y1=dnorm(mu.x, mu.x, sigma.x), col="blue", lwd=2)
lines(x.vals, dnorm(x.vals, mu.y, sigma.y), type="l", col="red", 
     lwd=2)
segments(x0=mu.y, y0=0, x1=mu.y, y1=dnorm(mu.y, mu.y, sigma.y), col="red", lwd=2)     
legend(x="topleft", legend=c("X~N(0.05,0.10^2)","Y~N(0.025,0.05^2)"),
       col=c("blue","red"), lwd=2)

# ---- 2.6 Solutions to Selected Problems
mu.R = 0.04
sigma.R = 0.09
W0 = 100000

# ---- 2.6 Solutions to Selected Problems
VaR.05 = W0*qnorm(0.05, mu.R, sigma.R)
VaR.05

# ---- 2.6 Solutions to Selected Problems
VaR.01 = W0*qnorm(0.01, mu.R, sigma.R)
VaR.01

# ---- 2.6 Solutions to Selected Problems
mu.r = 0.04
sigma.r = 0.09
W0 = 100000

# ---- 2.6 Solutions to Selected Problems
VaR.05 = W0*(exp(qnorm(0.05, mu.r, sigma.r)) - 1)
VaR.05

# ---- 2.6 Solutions to Selected Problems
VaR.01 = W0*(exp(qnorm(0.01, mu.r, sigma.r)) - 1)
VaR.01

# ---- 2.6 Solutions to Selected Problems
mu.r.12 = 12*mu.r
sigma.r.12 = sqrt(12)*sigma.r
VaR.05.12 = W0*(exp(qnorm(0.05, mu.r.12, sigma.r.12)) - 1)
VaR.05.12

# ---- 2.6 Solutions to Selected Problems
VaR.01.12 = W0*(exp(qnorm(0.01, mu.r.12, sigma.r.12)) - 1)
VaR.01.12

# ---- 2.6 Solutions to Selected Problems
x.vals = seq(0, 20, length=100)
plot(x.vals, dchisq(x.vals, df=1), type="l", lwd=2, lty=1, col=1, ylab="pdf", xlab="x")
lines(x.vals, dchisq(x.vals, df=2), lwd=2, lty=2, col=2)
lines(x.vals, dchisq(x.vals, df=5), lwd=2, lty=3, col=3)
lines(x.vals, dchisq(x.vals, df=10), lwd=2, lty=4, col=4)
legend(x="topright", legend=c("df=1", "df=2", "df=5", "df=10"), lwd=2, lty=1:4, col=1:4)
title("Chi-square distributions")

# ---- 2.6 Solutions to Selected Problems
x.vals = seq(-4, 4, length=100)
plot(x.vals, dt(x.vals, df=1), type="l", lwd=2, lty=1, col=1, 
     ylab="pdf", xlab="x", ylim=c(0, 0.4))
lines(x.vals, dt(x.vals, df=2), lwd=2, lty=2, col=2)
lines(x.vals, dt(x.vals, df=5), lwd=2, lty=3, col=3)
lines(x.vals, dt(x.vals, df=10), lwd=2, lty=4, col=4)
legend(x="topright", legend=c("df=1", "df=2", "df=5", "df=10"), lwd=2, lty=1:4, col=1:4)
title("Student's t distributions")

# ---- 2.6 Solutions to Selected Problems
PA = c(38.23, 41.29)
PC = c(41.11, 41.74)

# ---- 2.6 Solutions to Selected Problems
RA = (PA[2] - PA[1])/PA[1]
RA

# ---- 2.6 Solutions to Selected Problems
RC = (PC[2] - PC[1])/PC[1]
RC

# ---- 2.6 Solutions to Selected Problems
rA = log(1 + RA)
rA

# ---- 2.6 Solutions to Selected Problems
rC = log(1 + RC)
rC

# ---- 2.6 Solutions to Selected Problems
DC = 0.10
RC.total = (PC[2] + DC - PC[1])/PC[1]
RC.total

# ---- 2.6 Solutions to Selected Problems
DY = DC/PC[1]
DY

# ---- 2.6 Solutions to Selected Problems
RA.annual = (1 + RA)^12 - 1
RA.annual

# ---- 2.6 Solutions to Selected Problems
rA.annual = log(1 + RA.annual)
rA.annual

# ---- 2.6 Solutions to Selected Problems
xA = 8000/10000
xC = 1 - xA
c(xA, xC)

# ---- 2.6 Solutions to Selected Problems
R.p = xA*RA + xC*RC
r.p = log(1 + R.p)
c(R.p, r.p)

# ---- 2.6 Solutions to Selected Problems
e0 = 1.5
e1 = 1.3
p0.uk = 40
p1.uk = 45
p0.us = 60
p1.us = 58.5

# ---- 2.6 Solutions to Selected Problems
R.e = (e1 - e0)/e0
R.e

# ---- 2.6 Solutions to Selected Problems
R.uk = (p1.uk - p0.uk)/p0.uk
R.uk

# ---- 2.6 Solutions to Selected Problems
R.us = (p1.us - p0.us)/p0.us
R.us

# ---- 2.6 Solutions to Selected Problems
(1 + R.e)*(1 + R.uk) - 1
