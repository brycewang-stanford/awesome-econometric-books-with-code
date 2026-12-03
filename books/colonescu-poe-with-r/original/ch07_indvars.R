# ---- Chapter 7 Using Indicator Variables
rm(list=ls())
library(bookdown)
library(PoEdata)#for PoE datasets
library(knitr)  #for referenced tables with kable()
library(xtable) #makes data frame for kable
library(printr) #automatically prints output nicely
library(effects)
library(car)
library(AER)
library(broom) #for tidy lm output and function glance()
library(stats)
library(lmtest)#for coeftest() and other test functions 
library(stargazer) #nice and informative tables

# ---- 7.1 Factor Variables
library(stargazer); library(ggplot2)
data("utown", package="PoEdata")
utown$utown <- as.factor(utown$utown)
utown$pool <- as.factor(utown$pool)
utown$fplace <- as.factor(utown$fplace)
kable(summary.data.frame(utown), 
          caption="Summary for 'utown' dataset")

# ---- 7.2 Examples
mod4 <- lm(price~utown*sqft+age+pool+fplace, data=utown)
kable(tidy(mod4), caption="The 'house prices' model")

# ---- 7.2 Examples
bsqft <- 1000*coef(mod4)[["sqft"]]
bsqft1 <- 1000*(coef(mod4)[["sqft"]]+coef(mod4)[["utown1:sqft"]])

# ---- 7.2 Examples
data("cps4_small", package="PoEdata")
names(cps4_small)

# ---- 7.2 Examples
mod5 <- lm(wage~educ+black*female, data=cps4_small)
delta1 <- coef(mod5)[["black"]]
delta2 <- coef(mod5)[["female"]]
gamma <- coef(mod5)[["black:female"]]
blfm <- delta1+delta2+gamma
kable(tidy(mod5), caption="A wage-discrimination model")

# ---- 7.2 Examples
hyp <- c("black=0", "female=0", "black:female=0")
tab <- tidy(linearHypothesis(mod5, hyp))
kable(tab, 
caption="Testing a joint hypothesis for the 'wage' equation")

# ---- 7.3 Comparing Two Regressions: the Chow Test
dnosouth <- cps4_small[which(cps4_small$south==0),]#no south
dsouth <- cps4_small[which(cps4_small$south==1),] #south
mod5ns <- lm(wage~educ+black*female, data=dnosouth)
mod5s <- lm(wage~educ+black*female, data=dsouth)
mod6 <- lm(wage~educ+black*female+south/(educ+black*female),
                       data=cps4_small)
stargazer(mod6, mod5ns, mod5s, header=FALSE, 
  type=.stargazertype,
  title="Model comparison, 'wage' equation",
  keep.stat="n",digits=2, single.row=TRUE,
  intercept.bottom=FALSE)

# ---- 7.3 Comparing Two Regressions: the Chow Test
kable(anova(mod5, mod6), 
      caption="Chow test for the 'wage' equation")

# ---- 7.4 Indicator Variables in Log-Linear Models
data("cps4_small", package="PoEdata")
mod1 <- lm(log(wage)~educ+female, data=cps4_small)
approx <- 100*coef(mod1)[["female"]]
exact <- 100*(exp(coef(mod1)[["female"]])-1)

# ---- 7.5 The Linear Probability Model
# Linear probability example
data("coke", package="PoEdata")
mod2 <- lm(coke~pratio+disp_coke+disp_pepsi, data=coke)
kable(tidy(mod2), 
 caption="Linear probability model, the 'coke' example")

# ---- 7.5 The Linear Probability Model
# Graph for the linear probability model
b00 <- coef(mod2)[[1]]
b10 <- b00+coef(mod2)[["disp_coke"]]
b11 <- b10+coef(mod2)[["disp_pepsi"]]
b01 <-b11-coef(mod2)[["disp_coke"]]
b2 <- coef(mod2)[["pratio"]]
plot(coke$pratio, coke$coke, 
     ylab="Pr[coke]", xlab="price ratio")
abline(b00, b2, lty=2, col=2)
abline(b10,b2, lty=3, col=3)
abline(b11,b2, lty=4, col=4)
abline(b01,b2, lty=5, col=5)
legend("topright", c("00","10","11","01"),
       lty=c(2,3,4,5), col=c(2,3,4,5))

# ---- 7.6 Treatment Effects
# Project STAR, an application of the simple difference estimator
data("star", package="PoEdata")
attach(star)
vars <- c("totalscore","small","tchexper","boy",
          "freelunch","white_asian","tchwhite","tchmasters",
            "schurban","schrural")
starregular <- star[which(small==0),vars]
starsmall <- star[which(small==1),vars]
detach(star)
stargazer(starregular, type=.stargazertype, header=FALSE,
title="Dataset 'star' for regular classes")

# ---- 7.6 Treatment Effects
stargazer(starsmall, type=.stargazertype, header=FALSE,
title="Dataset 'star' for small classes")

# ---- 7.6 Treatment Effects
mod3 <- lm(totalscore~small, data=star)
b2 <- coef(mod3)[["small"]]

# ---- 7.6 Treatment Effects
school <- as.factor(star$schid)#creates dummies for schools
mod4 <- lm(totalscore~small+tchexper, data=star)
mod5 <- lm(totalscore~small+tchexper+school, data=star)
b2n <- coef(mod4)[["small"]]
b2s <- coef(mod5)[["small"]]
anova(mod4, mod5)

# ---- 7.6 Treatment Effects
mod6 <- lm(small~boy+white_asian+tchexper+freelunch, data=star)
kable(tidy(mod6), 
  caption="Checking random assignment in the 'star' dataset")

# ---- 7.6 Treatment Effects
fstat <- glance(mod6)$statistic
pf <- glance(mod6)$p.value

# ---- 7.7 The Difference-in-Differences Estimator
data("njmin3", package="PoEdata")
mod1 <- lm(fte~nj*d, data=njmin3)
mod2 <- lm(fte~nj*d+
             kfc+roys+wendys+co_owned, data=njmin3)
mod3 <- lm(fte~nj*d+
             kfc+roys+wendys+co_owned+
             southj+centralj+pa1, data=njmin3)
stargazer(mod1,mod2,mod3, 
          type=.stargazertype,
          title="Difference in Differences example",
          header=FALSE, keep.stat="n",digits=2 
#         single.row=TRUE, intercept.bottom=FALSE
          )

# ---- 7.7 The Difference-in-Differences Estimator
# t-ratio for delta, the D-in-D estimator:
tdelta <- summary(mod1)$coefficients[4,3]

# ---- 7.7 The Difference-in-Differences Estimator
b1 <- coef(mod1)[[1]]
b2 <- coef(mod1)[["nj"]]
b3 <- coef(mod1)[["d"]]
delta <- coef(mod1)[["nj:d"]]
C <- b1+b2+b3+delta
E <- b1+b3
B <- b1+b2
A <- b1
D <- E+(B-A)
# This creates an empty plot:
plot(1, type="n", xlab="period", ylab="fte", xaxt="n",
     xlim=c(-0.01, 1.01), ylim=c(18, 24))
segments(x0=0, y0=A, x1=1, y1=E, lty=1, col=2)#control
segments(x0=0, y0=B, x1=1, y1=C, lty=3, col=3)#treated
segments(x0=0, y0=B, x1=1, y1=D,      #counterfactual
         lty=4, col=4)
legend("topright", legend=c("control", "treated", 
    "counterfactual"), lty=c(1,3,4), col=c(2,3,4))
axis(side=1, at=c(0,1), labels=NULL)

# ---- 7.8 Using Panel Data
mod3 <- lm(demp~nj, data=njmin3)
kable(tidy(summary(mod3)), 
  caption="Difference in differences with panel data")

# ---- 7.8 Using Panel Data
(smod3 <- summary(mod3))

# ---- 7.9.1 Extracting Various Information
library(broom)
mod5 <- mod5 <- lm(wage~educ+black*female, data=cps4_small)
smod5 <- summary(mod5)
gmod5 <- glance(mod5) #from package 'broom'
names(mod5)

# ---- 7.9.1 Extracting Various Information
names(smod5)

# ---- 7.9.1 Extracting Various Information
names(gmod5)

# ---- 7.9.1 Extracting Various Information
# Examples:
head(mod5$fitted.values)

# ---- 7.9.1 Extracting Various Information
head(mod5$residuals)#head of residual vector

# ---- 7.9.1 Extracting Various Information
smod5$r.squared

# ---- 7.9.1 Extracting Various Information
smod5$fstatistic # F-stat. and its degrees of freedom

# ---- 7.9.1 Extracting Various Information
gmod5$statistic #the F-statistic of the model

# ---- 7.9.1 Extracting Various Information
mod5$df.residual

# ---- 7.9.1 Extracting Various Information
N <- nobs(mod5)
yhat <- fitted(mod5) # fitted values
ehat <- resid(mod5)  # estimated residuals
allcoeffs <- coef(mod5) # only coefficients, no statistics
coef(mod5)[[2]] #or:

# ---- 7.9.1 Extracting Various Information
coef(mod5)[["educ"]]

# ---- 7.9.1 Extracting Various Information
coeftest(mod5)# all coefficients and their statistics

# ---- 7.9.1 Extracting Various Information
# The 'tidy()' function is from the package 'broom':
tabl <- tidy(mod5) #this gives the same result as coeftest()
kable(tabl, caption=" Example of using the function 'tidy'")

# ---- 7.9.2 ggplot2, An Excellent Data Visualising Tool
library(ggplot2)
data("utown", package="PoEdata")
fpool <- as.factor(utown$pool)
futown <- as.factor(utown$utown)
ggplot(data = utown) + 
  geom_point(mapping = aes(x = sqft, y = price, 
  color = fpool, shape=fpool))
ggplot(data = utown) + 
  geom_point(mapping = aes(x = sqft, y = price, 
  color = futown, shape=futown))
