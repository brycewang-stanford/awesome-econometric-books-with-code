# ---- Chapter 6 Further Inference in Multiple Regression
rm(list=ls())
library(PoEdata) #for PoE datasets
library(knitr) #for referenced tables with kable()
library(xtable) #makes data frame for kable
library(printr) #automatically prints output nicely
library(effects)
library(car)
library(AER)
library(broom) #for tidy lm output and function glance()
library(stats)

# ---- 6.2 Testing Simultaneous Hypotheses
alpha <- 0.05
data("andy", package="PoEdata")
N <- NROW(andy) #Number of observations in dataset
K <- 4 #Four Betas in the unrestricted model
J <- 2 #Because Ho has two restrictions
fcr <- qf(1-alpha, J, N-K)
mod1 <- lm(sales~price+advert+I(advert^2), data=andy)
anov <- anova(mod1)
anov # prints 'anova' table for the unrestricted model

# ---- 6.2 Testing Simultaneous Hypotheses
SSEu <- anov[4, 2]
mod2 <- lm(sales~price, data=andy) # restricted
anov <- anova(mod2)
anov # prints the 'anova' table for the restrictred model

# ---- 6.2 Testing Simultaneous Hypotheses
SSEr <- anov[2,2]
fval <- ((SSEr-SSEu)/J) / (SSEu/(N-K))
pval <- 1-pf(fval, J, N-K)

# ---- 6.2 Testing Simultaneous Hypotheses
Hnull <- c("advert=0", "I(advert^2)=0")
linearHypothesis(mod1,Hnull)

# ---- 6.2 Testing Simultaneous Hypotheses
summary(mod1)

# ---- 6.2 Testing Simultaneous Hypotheses
smod1 <- summary(mod1)
kable(tidy(smod1), caption="Tidy 'summary(mod1)' output")

# ---- 6.2 Testing Simultaneous Hypotheses
fval <- smod1$fstatistic

# ---- 6.2 Testing Simultaneous Hypotheses
library(broom)
kable(tidy(mod1), caption="'Tidy(mod1)' output")

# ---- 6.2 Testing Simultaneous Hypotheses
glance(mod1)$statistic #Retrieves the F-statistic

# ---- 6.2 Testing Simultaneous Hypotheses
names(glance(mod1)) #Shows what is available in 'glance'

# ---- 6.2 Testing Simultaneous Hypotheses
kable(glance(mod1), 
 caption="Function 'glance(mod1)' output", digits=2, 
 col.names=(c("Rsq","AdjRsq","sig","F",
 "pF","K","logL","AIC","BIC","dev","df.res")))

# ---- 6.2 Testing Simultaneous Hypotheses
hyp <- c("advert+3.8*I(advert^2)=1", 
"(Intercept)+6*price+1.9*advert+3.61*I(advert^2)=80")
lhout <- tidy(linearHypothesis(mod1,hyp))
kable(lhout,
 caption="Joint hypotheses with the 'linearHypothesis' function")

# ---- 6.3 Omitted Variable Bias
data("edu_inc", package="PoEdata")
mod1 <- lm(faminc~he+we, data=edu_inc)
mod2 <- lm(faminc~he, data=edu_inc)
kable(tidy(mod1), caption="The correct model")

# ---- 6.3 Omitted Variable Bias
kable(tidy(mod2), 
  caption="The incorrect model ('we' omitted)")

# ---- 6.4 Irrelevant Variables
mod3 <- lm(faminc~he+we+kl6, data=edu_inc)
mod4 <- lm(faminc~he+we+kl6+xtra_x5+xtra_x6, data=edu_inc)
kable(tidy(mod3), caption="Correct 'faminc' model")

# ---- 6.4 Irrelevant Variables
kable(tidy(mod4), 
 caption="Incorrect 'faminc' with irrelevant variables")

# ---- 6.5 Model Selection Criteria
mod1 <- lm(faminc~he, data=edu_inc)
mod2 <- lm(faminc~he+we, data=edu_inc)
mod3 <- lm(faminc~he+we+kl6, data=edu_inc)
mod4 <- lm(faminc~he+we+kl6+xtra_x5+xtra_x6, data=edu_inc)
r1 <- as.numeric(glance(mod1))
r2 <- as.numeric(glance(mod2))
r3 <- as.numeric(glance(mod3))
r4 <- as.numeric(glance(mod4))
tab <- data.frame(rbind(r1, r2, r3, r4))[,c(1,2,8,9)]
row.names(tab) <- c("he","he, we","he, we, kl6",
                    "he, we, kl6, xtra_x5, xtra_x6")
kable(tab, 
 caption="Model comparison, 'faminc' ", digits=4, 
 col.names=c("Rsq","AdjRsq","AIC","BIC"))

# ---- 6.5 Model Selection Criteria
library(stats)
smod1 <- summary(mod1)
Rsq <- smod1$r.squared
AdjRsq <- smod1$adj.r.squared
aic <- AIC(mod1)
bic <- BIC(mod1)
c(Rsq, AdjRsq, aic, bic)

# ---- 6.5 Model Selection Criteria
mod3 <- lm(faminc~he+we+kl6, data=edu_inc)
resettest(mod3, power=2, type="fitted")

# ---- 6.5 Model Selection Criteria
resettest(mod3, power=2:3, type="fitted")

# ---- 6.6 Collinearity
data("cars", package="PoEdata")
mod1 <- lm(mpg~cyl, data=cars)
kable(tidy(mod1), caption="A simple linear 'mpg' model")

# ---- 6.6 Collinearity
mod2 <- lm(mpg~cyl+eng+wgt, data=cars)
kable(tidy(mod2), caption="Multivariate 'mpg' model")

# ---- 6.6 Collinearity
mod2 <- lm(mpg~cyl+eng+wgt, data=cars)
tab <- tidy(vif(mod2))
kable(tab, 
caption="Variance inflation factors for the 'mpg' regression model",
  col.names=c("regressor","VIF"))

# ---- 6.7 Prediction and Forecasting
predpoint <- data.frame(price=6, advert=1.9)
mod3 <- lm(sales~price+advert+I(advert^2), data=andy)
kable(tidy(predict(mod3, newdata=predpoint,
    interval="prediction")), 
    caption="Forecasting in the quadratic 'andy' model")
