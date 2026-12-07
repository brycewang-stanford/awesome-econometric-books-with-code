# ---- 10.1.1.2 The rugarch package
library(rugarch)
library(PerformanceAnalytics)
arch1.spec = ugarchspec(variance.model = list(garchOrder=c(1,0)),
                        mean.model = list(armaOrder=c(0,0)),
                        fixed.pars=list(mu = 0, omega=0.5, alpha1=0.5))

# ---- 10.1.1.2 The rugarch package
set.seed(123)
arch1.sim = ugarchpath(arch1.spec, n.sim=1000)
class(arch1.sim)

# ---- 10.1.1.2 The rugarch package
slotNames(arch1.sim)

# ---- 10.1.1.2 The rugarch package
names(arch1.sim@path)

# ---- 10.1.1.2 The rugarch package
library(sp)
graphics::par(mfrow=c(2,1))
   sp::plot(arch1.sim, which=2)
   sp::plot(arch1.sim, which=1)

# ---- 10.1.1.2 The rugarch package
graphics::par(mfrow=c(1,1))

# ---- 10.1.1.2 The rugarch package
as.numeric(var(arch1.sim@path$seriesSim))

# ---- 10.1.1.2 The rugarch package
kurtosis(arch1.sim@path$seriesSim)

# ---- 10.2.1 Statistical Properties of the GARCH(1,1) Model
garch11.spec = ugarchspec(variance.model = list(garchOrder=c(1,1)), 
                          mean.model = list(armaOrder=c(0,0)),
                          fixed.pars=list(mu = 0, omega=0.1, 
                                          alpha1=0.1, beta1 = 0.8))

# ---- 10.2.1 Statistical Properties of the GARCH(1,1) Model
set.seed(123)
garch11.sim = ugarchpath(garch11.spec, n.sim=1000)

# ---- 10.2.1 Statistical Properties of the GARCH(1,1) Model
sd(garch11.sim@path$seriesSim)

# ---- 10.2.1 Statistical Properties of the GARCH(1,1) Model
kurtosis(garch11.sim@path$seriesSim)
