# ---- Chapter 5 The Multiple Regression Model
rm(list=ls())
library(PoEdata)
library(knitr)
library(xtable)
library(printr)
library(effects)
library(car)
library(AER)
library(broom)

# ---- 5.2 Example: Big Andy’s Hamburger Sales
# Summary statistics
data(andy)
s=tidy(andy)[,c(1:5,8,9)]
kable(s,caption="Summary statistics for dataset $andy$")

# ---- 5.2 Example: Big Andy’s Hamburger Sales
# The basic *andy* model
data("andy",package="PoEdata")
mod1 <- lm(sales~price+advert, data=andy)
smod1 <- data.frame(xtable(summary(mod1)))
kable(smod1, 
caption="The basic multiple regression model", 
col.names=c("coefficient", "Std. Error", "t-value", "p-value"),
align="c", digits=3)

# ---- 5.2 Example: Big Andy’s Hamburger Sales
effprice <- effect("price", mod1)
plot(effprice)

# ---- 5.2 Example: Big Andy’s Hamburger Sales
summary(effprice)

# ---- 5.2 Example: Big Andy’s Hamburger Sales
alleffandy <- allEffects(mod1)
plot(alleffandy)

# ---- 5.2 Example: Big Andy’s Hamburger Sales
# Another example of using the function effect()
mod2 <- lm(sales~price+advert+I(advert^2), data=andy)
summary(mod2)

# ---- 5.2 Example: Big Andy’s Hamburger Sales
plot(effect("I(advert^2)", mod2))

# ---- 5.2 Example: Big Andy’s Hamburger Sales
mod1 <- lm(sales~price+advert, data=andy)
smod1 <- summary(mod1)
df <- mod1$df.residual
N <- nobs(mod1)
b1 <- coef(mod1)[[1]] #or
b2 <- coef(mod1)[["price"]]
b3 <- coef(mod1)[["advert"]]
sighat2 <- smod1$sigma^2
anov <- anova(mod1)
SSE <- anov[3,2]
SST <- sum(anov[,2]) #sum of column 2 in anova
SSR <- SST-SSE
kable(data.frame(vcov(mod1)), align='c', digits=3,
      caption="The coefficient covariance matrix",
      col.names=c("(Intercept)", "price", "advert"))

# ---- 5.3 Interval Estimation in Multiple Regression
varb1 <- vcov(mod1)[1,1]
varb2 <- vcov(mod1)[2,2]
varb3 <- vcov(mod1)[3,3]
covb1b2 <- vcov(mod1)[1,2]
covb1b3 <- vcov(mod1)[1,3]
covb2b3 <- vcov(mod1)[2,3]
seb2 <- sqrt(varb2) #standard error of b2
seb3 <- sqrt(varb3)

# ---- 5.3 Interval Estimation in Multiple Regression
alpha <- 0.05
tcr <- qt(1-alpha/2, df)
lowb2 <- b2-tcr*seb2
upb2 <- b2+tcr*seb2
lowb3 <- b3-tcr*seb3
upb3 <- b3+tcr*seb3
confints <- confint(mod1, parm=c("price", "advert"), level=0.95)
kable(data.frame(confints), 
  caption="Confidence intervals for 'price' and 'advert'", 
  align="c", col.names=c("lowb", "upb"), digits=4)

# ---- 5.3 Interval Estimation in Multiple Regression
alpha <- 0.1
tcr <- qt(1-alpha/2, df)
a1 <- 0
a2 <- -0.4
a3 <- 0.8
L <- a1*b1+a2*b2+a3*b3
varL <- a1^2*varb1+a2^2*varb2+a3^2*varb3+
  2*a1*a2*covb1b2+2*a1*a3*covb1b3+2*a2*a3*covb2b3
seL <- sqrt(varL)
lowbL <- L-tcr*seL
upbL <- L+tcr*seL

# ---- 5.3 Interval Estimation in Multiple Regression
a <- c(0, -0.4, 0.8) # vector
b <- as.numeric(coef(mod1))# vector of coefficients
L <- L <- sum(a*b) # sum of elementwise products
V <- vcov(mod1) # the variance-covariance matrix
A <- as.vector(a) # (indeed not necessary)
varL <- as.numeric(t(A) %*% V %*% A)

# ---- 5.4 Hypothesis Testing in Multiple Regression
alpha <- 0.05
df <- mod1$df.residual
tcr <- qt(1-alpha/2, df)
b2 <- coef(mod1)[["price"]]
seb2 <- sqrt(vcov(mod1)[2,2])
t <- b2/seb2

# ---- 5.4 Hypothesis Testing in Multiple Regression
t <- b2/seb2
pval <- 2*(1-pt(abs(t), df)) #two-tail test

# ---- 5.4 Hypothesis Testing in Multiple Regression
alpha <- 0.05
df <- mod1$df.residual
tcr <- qt(1-alpha/2, df)
b3 <- coef(mod1)[[3]]
seb3 <- sqrt(vcov(mod1)[3,3])
tval <- b3/seb3

# ---- 5.4 Hypothesis Testing in Multiple Regression
pval <- 2*(1-pt(abs(tval), df))

# ---- 5.4 Hypothesis Testing in Multiple Regression
alpha <- 0.05
tval <- b2/seb2
tcr <- -qt(1-alpha, df) #left-tail test
pval <- pt(tval, df)

# ---- 5.4 Hypothesis Testing in Multiple Regression
tval <- (b3-1)/seb3
pval <- 1-pt(tval,df)

# ---- 5.4 Hypothesis Testing in Multiple Regression
A <- as.vector(c(0, -0.2, -0.5))
V <- vcov(mod1)
L <- as.numeric(t(A) %*% coef(mod1))
seL <- as.numeric(sqrt(t(A) %*% V %*% A))
tval <- L/seL
pval <- 1-pt(tval, df) # the result (p-value)

# ---- 5.4 Hypothesis Testing in Multiple Regression
hypothesis <- "-0.2*price = 0.5*advert"
test <- linearHypothesis (mod1, hypothesis)
Fstat <- test$F[2]
pval <- 1-pf(Fstat, 1, df)

# ---- 5.4 Hypothesis Testing in Multiple Regression
kable(test, caption="The `linearHypothesis()` object")

# ---- 5.5 Polynomial Regression Models
mod2 <- lm(sales~price+advert+I(advert^2),data=andy)
smod2 <- summary(mod2)
tabl <- data.frame(xtable(smod2))
names(tabl) <- c("Estimate", 
                 "Std. Error", "t", "p-Value")
kable(tabl, digits=3, align='c',
  caption="The quadratic version of the $andy$ model")

# ---- 5.5 Polynomial Regression Models
advlevels <- c(0.5, 2)
b3 <- coef(mod2)[[3]]
b4 <- coef(mod2)[[4]]
DsDa <- b3+b4*advlevels

# ---- 5.5 Polynomial Regression Models
alpha <- 0.05
df <- mod2$df.residual
tcr <- qt(1-alpha/2, df)
g <- (1-b3)/(2*b4)
g3 <- -1/(2*b4)
g4 <- -(1-b3)/(2*b4^2)
varb3 <- vcov(mod2)[3,3]
varb4 <- vcov(mod2)[4,4]
covb3b4 <- vcov(mod2)[3,4]
varg <- g3^2*varb3+g4^2*varb4+2*g3*g4*covb3b4
seg <- sqrt(varg)
lowbg <- g-tcr*seg
upbg <- g+tcr*seg

# ---- 5.6 Interaction Terms in Linear Regression
data("pizza4",package="PoEdata")
mod3 <- lm(pizza~age*income, data=pizza4)
summary(mod3)

# ---- 5.6 Interaction Terms in Linear Regression
inc <- c(25, 90)
b2 <- coef(mod3)[[2]]
b4 <- coef(mod3)[[4]]
(DpDa <- b2+b4*inc)

# ---- 5.6 Interaction Terms in Linear Regression
data(cps4_small)
meduc <- mean(cps4_small$educ)
mexper <- mean(cps4_small$exper)
mod4 <- lm(log(wage)~educ*exper+I(exper^2), data=cps4_small)
smod4 <- data.frame(xtable(summary(mod4)))
b3 <- coef(mod4)[[3]]
b4 <- coef(mod4)[[4]]
b5 <- coef(mod4)[[5]]
pDwDex <- 100*(b3+b4*meduc+2*b5*mexper)

# ---- 5.6 Interaction Terms in Linear Regression
kable(smod4, caption="Wage equation with interaction and quadratic terms")

# ---- 5.6 Interaction Terms in Linear Regression
bexper <- coef(mod4)[["exper"]]
bint <- coef(mod4)[["educ:exper"]]
bsqr <- coef(mod4)[["I(exper^2)"]]
pDwDex <- 100*(bexper+bint*meduc+2*bsqr*mexper)

# ---- 5.7 Goodness-of-Fit in Multiple Regression
mod1 <- lm(sales~price+advert, data=andy)
smod1 <- summary(mod1)
Rsq <- smod1$r.squared
anov <- anova(mod1)
dfr <- data.frame(anov)
kable(dfr, caption="Anova table for the basic *andy* model")
