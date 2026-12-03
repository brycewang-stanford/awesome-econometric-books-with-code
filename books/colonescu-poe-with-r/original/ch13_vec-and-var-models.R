# ---- Chapter 13 VEC and VAR Models
rm(list=ls()) #Removes all items in Environment!
library(tseries) # for `adf.test()`
library(dynlm) #for function `dynlm()`
library(vars) # for function `VAR()`
library(nlWaldTest) # for the `nlWaldtest()` function
library(lmtest) #for `coeftest()` and `bptest()`.
library(broom) #for `glance(`) and `tidy()`
library(PoEdata) #for PoE4 datasets
library(car) #for `hccm()` robust standard errors
library(sandwich)
library(knitr) #for `kable()`
library(forecast)

# ---- 13.2 Estimating a VEC Model
data("gdp", package="PoEdata")
gdp <- ts(gdp, start=c(1970,1), end=c(2000,4), frequency=4)

ts.plot(gdp[,"usa"],gdp[,"aus"], type="l", 
        lty=c(1,2), col=c(1,2))
legend("topleft", border=NULL, legend=c("USA","AUS"), 
       lty=c(1,2), col=c(1,2))

# ---- 13.2 Estimating a VEC Model
adf.test(gdp[,"usa"])

# ---- 13.2 Estimating a VEC Model
adf.test(gdp[,"aus"])

# ---- 13.2 Estimating a VEC Model
adf.test(diff(gdp[,"usa"]))

# ---- 13.2 Estimating a VEC Model
adf.test(diff(gdp[,"aus"]))

# ---- 13.2 Estimating a VEC Model
cint1.dyn <- dynlm(aus~usa-1, data=gdp)
kable(tidy(cint1.dyn), digits=3,
  caption="The results of the cointegration equation 'cint1.dyn'")

# ---- 13.2 Estimating a VEC Model
ehat <- resid(cint1.dyn)
cint2.dyn <- dynlm(d(ehat)~L(ehat)-1)
summary(cint2.dyn)

# ---- 13.2 Estimating a VEC Model
vecaus<- dynlm(d(aus)~L(ehat), data=gdp)
vecusa <- dynlm(d(usa)~L(ehat), data=gdp)
tidy(vecaus)

# ---- 13.2 Estimating a VEC Model
tidy(vecusa)

# ---- 13.3 Estimating a VAR Model
data("fred", package="PoEdata")
fred <- ts(fred, start=c(1960,1),end=c(2009,4),frequency=4)
ts.plot(fred[,"c"],fred[,"y"], type="l", 
        lty=c(1,2), col=c(1,2))
legend("topleft", border=NULL, legend=c("c","y"), 
       lty=c(1,2), col=c(1,2))

# ---- 13.3 Estimating a VAR Model
Acf(fred[,"c"])
Acf(fred[,"y"])
adf.test(fred[,"c"])

# ---- 13.3 Estimating a VAR Model
adf.test(fred[,"y"])

# ---- 13.3 Estimating a VAR Model
adf.test(diff(fred[,"c"]))

# ---- 13.3 Estimating a VAR Model
adf.test(diff(fred[,"y"]))

# ---- 13.3 Estimating a VAR Model
cointcy <- dynlm(c~y, data=fred)
ehat <- resid(cointcy)
adf.test(ehat)

# ---- 13.3 Estimating a VAR Model
library(vars)
Dc <- diff(fred[,"c"])
Dy <- diff(fred[,"y"])
varmat <- as.matrix(cbind(Dc,Dy))
varfit <- VAR(varmat) # `VAR()` from package `vars`
summary(varfit)

# ---- 13.4 Impulse Responses and Variance Decompositions
impresp <- irf(varfit)
plot(impresp)

# ---- 13.4 Impulse Responses and Variance Decompositions
plot(fevd(varfit)) # `fevd()` is in package `vars`
