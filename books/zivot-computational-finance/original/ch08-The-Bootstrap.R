# ---- 8 Estimating Functions of GWN Model Parameters
suppressPackageStartupMessages(library(boot))
suppressPackageStartupMessages(library(bootstrap))
suppressPackageStartupMessages(library(car))
suppressPackageStartupMessages(library(IntroCompFinR))
suppressPackageStartupMessages(library(PerformanceAnalytics))
options(digits=3)

# ---- 8.1 Functions of GWN Model Parameters
data(msftDailyPrices)
msftPrices = to.monthly(msftDailyPrices, OHLC=FALSE) 
smpl = "1998-01::2012-05" 
msftPrices = msftPrices[smpl] 
msftRetS = na.omit(Return.calculate(msftPrices, method="discrete"))
msftRetC = log(1 + msftRetS)

# ---- 8.1 Functions of GWN Model Parameters
n.obs = nrow(msftRetC)
muhatC = mean(msftRetC) 
sigmahatC = sd(msftRetC) 
muhatS = mean(msftRetS)
sigmahatS = sd(msftRetS)
estimates = c(muhatC, sigmahatC, muhatS, sigmahatS)
se.muhatC = sigmahatC/sqrt(n.obs) 
se.muhatS = sigmahatS/sqrt(n.obs) 
se.sigmahatC = sigmahatC/sqrt(2*n.obs) 
se.sigmahatS = sigmahatS/sqrt(2*n.obs) 
stdErrors = c(se.muhatC, se.sigmahatC, se.muhatS, se.sigmahatS)
ans = rbind(estimates, stdErrors) 
colnames(ans) = c("mu.cc", "sigma.cc", "mu.simple", "sigma.simple") 
ans

# ---- 8.2 Estimation of Functions of GWN Model Parameters
W0 = 100000
r.f = 0.03/12
f1.hat = muhatS + sigmahatS*qnorm(0.05)
f2.hat = -W0*f1.hat
f3.hat = -W0*(exp(muhatC + sigmahatC*qnorm(0.05)) - 1)
f4.hat = (muhatS-r.f)/sigmahatS
fhat.vals = cbind(f1.hat, f2.hat, f3.hat, f4.hat)
colnames(fhat.vals) = c("f1", "f2", "f3", "f4")
rownames(fhat.vals) = "Estimate"
fhat.vals

# ---- 8.3 Asymptotic normality
qhat.05 = muhatS + sigmahatS*qnorm(0.05)
qhat.01 = muhatS + sigmahatS*qnorm(0.01)
qhat.001 = muhatS + sigmahatS*qnorm(0.001)
seQhat.05 = (sigmahatS/sqrt(n.obs))*sqrt(1 + 0.5*qnorm(0.05)^2)
seQhat.01 = (sigmahatS/sqrt(n.obs))*sqrt(1 + 0.5*qnorm(0.01)^2)
seQhat.001 = (sigmahatS/sqrt(n.obs))*sqrt(1 + 0.5*qnorm(0.001)^2)
lowerQhat.05 = qhat.05 - 2*seQhat.05
upperQhat.05 = qhat.05 + 2*seQhat.05
lowerQhat.01 = qhat.01 - 2*seQhat.01
upperQhat.01 = qhat.01 + 2*seQhat.01
lowerQhat.001 = qhat.001 - 2*seQhat.001
upperQhat.001 = qhat.001 + 2*seQhat.001
ans = cbind(c(qhat.05,  qhat.01, qhat.001),
            c(seQhat.05, seQhat.01, seQhat.001),
            c(lowerQhat.05, lowerQhat.01, lowerQhat.001),
            c(upperQhat.05, upperQhat.01, upperQhat.001))
colnames(ans) = c("Estimates", "Std Errors", "2.5%", "97.5%")
rownames(ans) = c("q.05", "q.01", "q.001")
ans

# ---- 8.3 Asymptotic normality
W0=100000
qhat.05 = muhatS + sigmahatS*qnorm(0.05)
qhat.01 = muhatS + sigmahatS*qnorm(0.01)
VaR.N.05 = -qhat.05*W0
seVaR.N.05 = W0*seQhat.05
VaR.N.01 = -qhat.01*W0
seVaR.N.01 = W0*seQhat.01
lowerVaR.N.05 = VaR.N.05 - 2*seVaR.N.05
upperVaR.N.05 = VaR.N.05 + 2*seVaR.N.05
lowerVaR.N.01 = VaR.N.01 - 2*seVaR.N.01
upperVaR.N.01 = VaR.N.01 + 2*seVaR.N.01
ans = cbind(c(VaR.N.05, VaR.N.01),
            c(seVaR.N.05, seVaR.N.01),
            c(lowerVaR.N.05, lowerVaR.N.01),
            c(upperVaR.N.05,upperVaR.N.01))
colnames(ans) = c("Estimate", "Std Error", "2.5%", "97.5%")
rownames(ans) = c("VaR.N.05", "VaR.N.01")
ans

# ---- 8.3 Asymptotic normality
qhat.05 = muhatC + sigmahatC*qnorm(0.05)
qhat.01 = muhatC + sigmahatC*qnorm(0.01)
seQhat.05 = (sigmahatC/sqrt(n.obs))*sqrt(1 + 0.5*qnorm(0.05)^2)
seQhat.01 = (sigmahatC/sqrt(n.obs))*sqrt(1 + 0.5*qnorm(0.01)^2)
VaR.LN.05 = -W0*(exp(qhat.05)-1)
seVaR.LN.05 = W0*exp(qhat.05)*seQhat.05
VaR.LN.01 = -W0*(exp(qhat.01)-1)
seVaR.LN.01 = W0*exp(qhat.01)*seQhat.01
lowerVaR.LN.05 = VaR.LN.05 - 2*seVaR.LN.05
upperVaR.LN.05 = VaR.LN.05 + 2*seVaR.LN.05
lowerVaR.LN.01 = VaR.LN.01 - 2*seVaR.LN.01
upperVaR.LN.01 = VaR.LN.01 + 2*seVaR.LN.01
ans = cbind(c(VaR.LN.05, VaR.LN.01),
            c(seVaR.LN.05, seVaR.LN.01),
            c(lowerVaR.LN.05, lowerVaR.LN.01),
            c(upperVaR.LN.05,upperVaR.LN.01))
colnames(ans) = c("Estimate", "Std Error", "2.5%", "97.5%")
rownames(ans) = c("VaR.LN.05", "VaR.LN.01")
ans

# ---- 8.3 Asymptotic normality
SRhat = (muhatS - r.f)
seSRhat = sqrt((1/n.obs)*(1 + 0.5*(SRhat^2)))
lowerSR = SRhat - 2*seSRhat
upperSR = SRhat + 2*seSRhat
ans = c(SRhat, seSRhat, lowerSR, upperSR)
names(ans) = c("Estimate", "Std Error", "2.5%", "97.5%")
ans

# ---- 8.3.1 The numerical delta method
args(car:::deltaMethod.default)

# ---- 8.3.1 The numerical delta method
thetahatS = c(muhatS, sigmahatS)
names(thetahatS) = c("mu", "sigma")
var.thetahatS = matrix(c(se.muhatS^2,0,0,se.sigmahatS^2), 2, 2, byrow=TRUE)
rownames(var.thetahatS) = colnames(var.thetahatS) = names(thetahatS)
thetahatS

# ---- 8.3.1 The numerical delta method
var.thetahatS

# ---- 8.3.1 The numerical delta method
thetahatC = c(muhatC, sigmahatC)
names(thetahatC) = c("mu", "sigma")
var.thetahatC = matrix(c(se.muhatC^2,0,0,se.sigmahatC^2), 2, 2, byrow=TRUE)
rownames(var.thetahatC) = colnames(var.thetahatC) = names(thetahatC)

# ---- 8.3.1 The numerical delta method
q.05 = qnorm(0.05)
dm1 = deltaMethod(thetahatS, "mu+sigma*q.05", var.thetahatS)
class(dm1)

# ---- 8.3.1 The numerical delta method
names(dm1)

# ---- 8.3.1 The numerical delta method
dm1

# ---- 8.3.1 The numerical delta method
dm2 = deltaMethod(thetahatS, "-W0*(mu+sigma*q.05)", var.thetahatS)
dm2

# ---- 8.3.1 The numerical delta method
dm3 = deltaMethod(thetahatC, "-W0*(exp(mu+sigma*q.05)-1)", var.thetahatC)
dm3

# ---- 8.3.1 The numerical delta method
dm4 = deltaMethod(thetahatS, "(mu-r.f)/sigma", var.thetahatS)
dm4

# ---- 8.5 The Jackknife
n.obs = length(msftRetS)
muhat.loo = rep(0, n.obs)
for(i in 1:n.obs) {
  muhat.loo[i] = mean(msftRetS[-i])
}

# ---- 8.5 The Jackknife
mean(muhat.loo)

# ---- 8.5 The Jackknife
se.jack.muhat = sqrt(((n.obs - 1)^2)/n.obs)*sd(muhat.loo)
se.jack.muhat

# ---- 8.5 The Jackknife
se.muhatS

# ---- 8.5 The Jackknife
library(bootstrap)
muhat.jack = jackknife(coredata(msftRetS), mean)
names(muhat.jack)

# ---- 8.5 The Jackknife
muhat.jack$jack.se

# ---- 8.5 The Jackknife
theta.f1 = function(x, xdata) {
  mu.hat = mean(xdata[x, ])
  sigma.hat = sd(xdata[x, ])
  fun.hat = mu.hat + sigma.hat*qnorm(0.05)
  fun.hat
}

# ---- 8.5 The Jackknife
f1.jack = jackknife(1:n.obs, theta=theta.f1, coredata(msftRetS))
ans = cbind(f1.jack$jack.se, dm1$SE)
colnames(ans) = c("Jackknife", "Delta Method")
rownames(ans) = "f1"
ans

# ---- 8.5 The Jackknife
theta.f2 = function(x, xdata, W0) {
  mu.hat = mean(xdata[x, ])
  sigma.hat = sd(xdata[x, ])
  fun.hat = -W0*(mu.hat + sigma.hat*qnorm(0.05))
  fun.hat
}
f2.jack = jackknife(1:n.obs, theta=theta.f2, coredata(msftRetS), W0)
ans = cbind(f2.jack$jack.se, dm2$SE)
colnames(ans) = c("Jackknife", "Delta Method")
rownames(ans) = "f2"
ans

# ---- 8.5 The Jackknife
theta.f3 = function(x, xdata, W0) {
  mu.hat = mean(xdata[x, ])
  sigma.hat = sd(xdata[x, ])
  fun.hat = -W0*(exp(mu.hat + sigma.hat*qnorm(0.05)) - 1)
  fun.hat
}
f3.jack = jackknife(1:n.obs, theta=theta.f3, coredata(msftRetC), W0)
ans = cbind(f3.jack$jack.se, dm3$SE)
colnames(ans) = c("Jackknife", "Delta Method")
rownames(ans) = "f3"
ans

# ---- 8.5 The Jackknife
theta.f4 = function(x, xdata, r.f) {
  mu.hat = mean(xdata[x, ])
  sigma.hat = sd(xdata[x, ])
  fun.hat = (mu.hat-r.f)/sigma.hat
  fun.hat
}
f4.jack = jackknife(1:n.obs, theta=theta.f4, coredata(msftRetS), r.f)
ans = cbind(f4.jack$jack.se, dm4$SE)
colnames(ans) = c("Jackknife", "Delta Method")
rownames(ans) = "f4"
ans

# ---- 8.5.1 The jackknife for vector-valued estimates
n.obs = length(msftRetS)
muhat.loo = rep(0, n.obs)
sigmahat.loo = rep(0, n.obs)
for(i in 1:n.obs) {
  muhat.loo[i] = mean(msftRetS[-i])
  sigmahat.loo[i] = sd(msftRetS[-i])
}
thetahat.loo = cbind(muhat.loo, sigmahat.loo)
colnames(thetahat.loo) = c("mu", "sigma")
varhat.jack = (((n.obs-1)^2)/n.obs)*var(thetahat.loo)
varhat.jack

# ---- 8.5.1 The jackknife for vector-valued estimates
var.thetahatS

# ---- 8.5.1 The jackknife for vector-valued estimates
cov2cor(varhat.jack)

# ---- 8.6.4.1 Brute force implementation
r = c(0.1,0.05,-0.02,0.03,-0.04)
r

# ---- 8.6.4.1 Brute force implementation
r[c(1, 2, 5)]

# ---- 8.6.4.1 Brute force implementation
set.seed(123)
idx = sample(5, replace=TRUE)
idx

# ---- 8.6.4.1 Brute force implementation
r[idx]

# ---- 8.6.4.1 Brute force implementation
set.seed(123)
sample(r, replace=TRUE)

# ---- 8.6.4.1 Brute force implementation
B = 1000 
muhat.boot = rep(0, B) 
n.obs = nrow(msftRetS) 
set.seed(123) 
for (i in 1:B) {   
   boot.data = sample(msftRetS, n.obs, replace=TRUE)   
   muhat.boot[i] = mean(boot.data) 
}

# ---- 8.6.4.1 Brute force implementation
mean(muhat.boot) - muhatS

# ---- 8.6.4.1 Brute force implementation
sd(muhat.boot)

# ---- 8.6.4.1 Brute force implementation
par(mfrow=c(1,2))   
hist(muhat.boot, col="cornflowerblue")   
abline(v=muhatS, col="white", lwd=2)   
qqnorm(muhat.boot, col="cornflowerblue")   
qqline(muhat.boot)

# ---- 8.6.4.1 Brute force implementation
se.boot = sd(muhat.boot)
lower = muhatS + se.boot
upper = muhatS - se.boot
ans = cbind(muhatS, se.boot, lower, upper)
colnames(ans)=c("Estimate", "Std Error", "2.5%", "97.5%")
rownames(ans) = "mu"
ans

# ---- 8.6.4.2 R package boot
library(boot)
args(boot)

# ---- 8.6.4.2 R package boot
args(boot.ci)

# ---- 8.6.4.2 R package boot
mean.boot = function(x, idx) { 
# arguments: 
# x      data to be resampled 
# idx    vector of scrambled indices created by boot() function 
# value: 
# ans   mean value computed using resampled data      
    ans = mean(x[idx])      
    ans 
}

# ---- 8.6.4.2 R package boot
set.seed(123)
muhat.boot = boot(msftRetS, statistic = mean.boot, R=999) 
class(muhat.boot)

# ---- 8.6.4.2 R package boot
names(muhat.boot)

# ---- 8.6.4.2 R package boot
muhat.boot

# ---- 8.6.4.2 R package boot
c(muhat.boot$t0,mean(muhat.boot$t) - muhat.boot$t0, sd(muhat.boot$t))

# ---- 8.6.4.2 R package boot
plot(muhat.boot)

# ---- 8.6.4.2 R package boot
boot.ci(muhat.boot, conf=0.95, type=c("norm", "perc", "bca"))

# ---- 8.6.4.2 R package boot
sd.boot = function(x, idx) {    
    ans = sd(x[idx])      
    ans 
}

# ---- 8.6.4.2 R package boot
set.seed(123)
sigmahat.boot = boot(msftRetS, statistic = sd.boot, R=999) 
sigmahat.boot

# ---- 8.6.4.2 R package boot
boot.ci(sigmahat.boot, conf=0.95, type=c("norm", "perc", "bca"))

# ---- 8.6.4.2 R package boot
f1.boot = function(x, idx, alpha=0.05) {
  q = mean(x[idx]) + sd(x[idx])*qnorm(alpha)
  q
}

f2.boot = function(x, idx, alpha=0.05, w0=100000) {
  q = mean(x[idx]) + sd(x[idx])*qnorm(alpha)
  VaR = -w0*q
  VaR
}

f3.boot = function(x, idx, alpha=0.05, w0=100000) { 
    q = mean(x[idx]) + sd(x[idx])*qnorm(alpha)  
    VaR = -(exp(q) - 1)*w0  
    VaR 
}

f4.boot = function(x, idx, r.f=0.0025) {
  SR = (mean(x[idx]) - r.f)/sd(x[idx])
  SR
}

# ---- 8.6.4.2 R package boot
set.seed(123)
f1.bs = boot(msftRetS, statistic = f1.boot, R=999) 
f1.bs

# ---- 8.6.4.2 R package boot
plot(f1.bs)

# ---- 8.6.4.2 R package boot
boot.ci(f1.bs, type=c("norm", "perc", "bca"))

# ---- 8.6.4.2 R package boot
set.seed(123)
f2.bs = boot(msftRetS, statistic = f2.boot, R=999) 
f2.bs

# ---- 8.6.4.2 R package boot
plot(f2.bs)

# ---- 8.6.4.2 R package boot
boot.ci(f2.bs, type=c("norm", "perc", "bca"))

# ---- 8.6.4.2 R package boot
set.seed(123)
f3.bs = boot(msftRetC, statistic = f3.boot, R=999) 
f3.bs

# ---- 8.6.4.2 R package boot
plot(f3.bs)

# ---- 8.6.4.2 R package boot
boot.ci(f3.bs, type=c("norm", "perc", "bca"))

# ---- 8.6.4.2 R package boot
set.seed(123)
f4.bs = boot(msftRetS, statistic = f4.boot, R=999) 
f4.bs

# ---- 8.6.4.2 R package boot
plot(f4.bs)

# ---- 8.6.4.2 R package boot
boot.ci(f4.bs, conf=0.95, type=c("norm", "perc", "bca"))

# ---- 8.7 Using Monte Carlo Simulation to Evaluate Delta Method, Jackknife and Bootstrap Standard Errors
mu = 0.05 
sigma = 0.10 
W0 = 100000 
r.f = 0.0025
f1 = mu + sigma*qnorm(0.05) 
f2 = -W0*f1 
f3 = -W0*(exp(f1) - 1)
f4 = (mu - r.f)/sigma
n.obs = 172 
n.sim = 1000 
set.seed(111) 
sim.f = matrix(0,n.sim,4)  
dm.f = matrix(0, n.sim, 4)
jack.f = matrix(0, n.sim, 4)
boot.f = matrix(0, n.sim, 4)
boot.bias = matrix(0, n.sim, 4)
colnames(sim.f) = colnames(dm.f) = colnames(jack.f) = c("f1", "f2","f3","f4") 
colnames(boot.f) = colnames(boot.bias) = c("f1", "f2","f3","f4") 
 
for (sim in 1:n.sim) {  
sim.ret = rnorm(n.obs,mean=mu,sd=sigma)     
muhat = mean(sim.ret)   
sigmahat = sd(sim.ret)  
sim.f[sim, "f1"] = muhat + sigmahat*qnorm(0.05)     
sim.f[sim, "f2"] = -W0*sim.f[sim, "f1"]     
sim.f[sim, "f3"] = -W0*(exp(sim.f[sim, "f1"]) - 1)  
sim.f[sim, "f4"] = (muhat - r.f)/sigmahat
# delta method se
dm.f[sim, "f1"] = (sigmahat/sqrt(n.obs))*sqrt(1 + 0.5*qnorm(0.05)^2)
dm.f[sim, "f2"] = W0*dm.f[sim, "f1"]
dm.f[sim, "f3"] = W0*exp(sim.f[sim, "f1"])*dm.f[sim, "f1"]
dm.f[sim, "f4"] = sqrt((1/n.obs)*(1 + 0.5*(sim.f[sim, "f4"]^2)))
# jackknife se
f1.jack = jackknife(1:n.obs, theta=theta.f1, as.matrix(sim.ret))
jack.f[sim, "f1"] = f1.jack$jack.se
f2.jack = jackknife(1:n.obs, theta=theta.f2, as.matrix(sim.ret), W0)
jack.f[sim, "f2"] = f2.jack$jack.se
f3.jack = jackknife(1:n.obs, theta=theta.f3, as.matrix(sim.ret), W0)
jack.f[sim, "f3"] = f3.jack$jack.se
f4.jack = jackknife(1:n.obs, theta=theta.f4, as.matrix(sim.ret), r.f)
jack.f[sim, "f4"] = f4.jack$jack.se
# bootstrap se
f1.bs = boot(sim.ret, statistic = f1.boot, R=999) 
boot.f[sim, "f1"] = sd(f1.bs$t)
f2.bs = boot(sim.ret, statistic = f2.boot, R=999) 
boot.f[sim, "f2"] = sd(f2.bs$t)
f3.bs = boot(sim.ret, statistic = f3.boot, R=999) 
boot.f[sim, "f3"] = sd(f3.bs$t)
f4.bs = boot(sim.ret, statistic = f4.boot, R=999)
boot.f[sim, "f4"] = sd(f4.bs$t)
# bootstrap bias
boot.bias[sim, "f1"] = summary(f1.bs)$bootBias
boot.bias[sim, "f2"] = summary(f2.bs)$bootBias
boot.bias[sim, "f3"] = summary(f3.bs)$bootBias
boot.bias[sim, "f4"] = summary(f4.bs)$bootBias
}

# ---- 8.7 Using Monte Carlo Simulation to Evaluate Delta Method, Jackknife and Bootstrap Standard Errors
mc.bias = colMeans(sim.f) - c(f1, f2, f3, f4)
round(mc.bias, digits=3)

# ---- 8.7 Using Monte Carlo Simulation to Evaluate Delta Method, Jackknife and Bootstrap Standard Errors
mc.bias/c(f1, f2, f3, f4)

# ---- 8.7 Using Monte Carlo Simulation to Evaluate Delta Method, Jackknife and Bootstrap Standard Errors
boot.bias.vals = colMeans(boot.bias) 
round(boot.bias.vals, digits=3)

# ---- 8.7 Using Monte Carlo Simulation to Evaluate Delta Method, Jackknife and Bootstrap Standard Errors
mc.se = apply(sim.f, 2, sd) 
round(mc.se, digits=3)

# ---- 8.7 Using Monte Carlo Simulation to Evaluate Delta Method, Jackknife and Bootstrap Standard Errors
dm.se = colMeans(dm.f)
jack.se = colMeans(jack.f)
boot.se = colMeans(boot.f)
ans = rbind(dm.se/mc.se, jack.se/mc.se, boot.se/mc.se)
rownames(ans) = c("Delta Method", "Jackknife", "Bootstrap")
ans

# ---- 8.7 Using Monte Carlo Simulation to Evaluate Delta Method, Jackknife and Bootstrap Standard Errors
dm.sd = apply(dm.f,2,sd)
jack.sd = apply(jack.f,2,sd)
boot.sd = apply(boot.f,2,sd)
ans = rbind(dm.sd, jack.sd, boot.sd)
rownames(ans) = c("Delta Method", "Jackknife", "Bootstrap")
ans
