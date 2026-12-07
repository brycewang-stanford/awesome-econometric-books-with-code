# aed16.R February 2021 For R

########## OVERVIEW OF aed16.R ##########
    
# R Program 
# copyright C 2021 by A. Colin Cameron
# Used for "Analysis of Economics Data: An Introduction to Econometrics"
# by A. Colin Cameron (2021) 

# To run you need file
#   AED_EARNINGS_COMPLETE.DTA
#   AED_DEMOCRACY.DTA
# in your directory

########## SETUP ##########
    
# Clear the workspace
rm(list=ls())  

# Install any packages used
install.packages("TeachingDemos") # For output file
install.packages("foreign")       # To read in Stata version 12 or earlier dataset
install.packages("car")           # For hypothesis tests
install.packages("sandwich")      # For robust standard errors
install.packages("jtools")        # For nicer regression output 
install.packages("huxtable")      # For tables of regression output
install.packages("dplyr")         # To create lagged variable
install.packages("olsrr")         # For diagnostics

# Create a log file with commands and results - requires package TeachingDemos
library(TeachingDemos)
txtStart("Chapter 16.txt")

############

# To run you need file
#   AED_EARNINGS_COMPLETE.DTA
#   AED_DEMOCRACY.DTA
# in your directory

############

# This R program does analysis for Chapter 16
#  16.1 MULTICOLLINEAR DATA
#  16.2 FAILURE OF MODEL ASSUMPTIONS
#  16.3 INCORRECT POPULATION MDOEL
#  16.4 REGRESSORS CORRELATED WITH ERRORS
#  16.5 HETEROSKEDASTIC ERRORS
#  16.6 CORRELATED ERRORS
#  16.7 EXAMPLE: DEMOCRACY AND GROWTH 
#  16.8 DIAGNOSTICS

############ DATA DESCRIPTION

# Annual Earnings for 842 male and female full-time workers
# aged 25-65 years old in 2010

##### 16.1 MULTICOLLINEARITY

# Read in the Stata data set - requires package foreign
# install library(foreign)
data.EARNINGS_COMPLETE = read.dta(file = "AED_EARNINGS_COMPLETE.DTA")

# Allow variables in database to be accessed simply by giving names
attach(data.EARNINGS_COMPLETE)

# Summarize the data set
summary(data.EARNINGS_COMPLETE)

# Regression - uses jtools package which needs sandwich package
library(sandwich)
library(jtools)
ols.base = lm(earnings ~ age+education)
summ(ols.linear, digits=3, robust = "HC1")

# Add interacgtion variable
ols.collinear = lm(earnings ~ age+education+agebyeduc)
summ(ols.collinear, digits=3, robust = "HC1")

# Joint hypothesis test requires packages car and sandwich
library(car)
robvar = vcovHC(ols.collinear, type="HC1")
linearHypothesis(ols.collinear,c("age=0", "agebyeduc=0"), vcov=robvar)
linearHypothesis(ols.collinear,c("education=0", "agebyeduc=0"), vcov=robvar)

# The regressors are highly correlated
cor(cbind(age, education, agebyeduc))
ols.check = lm(agebyeduc ~ age+education)
summary(ols.check)

#### 16.2 MODEL ASSUMPTIONS REVISITED

# No computations done

#### 16.3 INCORRECT POPULATION MDOEL

# No computations done

#### 16.4 REGRESSOTS CORRELATED WITH ERRORS

# No computations done

#### 16.5 HETEROSKEDASTIC ERRORS

# No computations done

#### 16.6 CORRELATED ERRORS

## Time series generated data
# Generate data
n <- 10000                # Sample size
set.seed(10101)
e = rnorm(n,0,1)  # e_t is underlying N(0,1) error
u <- numeric(n)
# Autocorrelated Errors u_t = 0.8*u_t-1 + e_t
u[1] <- 0
for( t in 2:n ) {
   u[t] <- 0.8*u[t-1] + e[t]
}
# Autocorrelated regressor x_t = 0.8*x_t-1 + v_t where v_t ~ N(0,1)
v = rnorm(n,0,1)
x <- numeric(n)
x[1] <- 0
for( t in 2:n ) {
    x[t] <- 0.8*x[t-1] + v[t]
}
# y_1t with serially correlated error
y1 = 1 + 2*x + u    
# y_2t is serially correlated but with i.i.d. error
# For this d.g.p. E[y2] = 1/(1-0.6) = 2.5 so initialize y2 = 2.5
y2 <- numeric(n)
y2[1] <- 2.5
for( t in 2:n ) {
    y2[t] <- 1 + 0.6*y2[t-1] + 2*x[t] + e[t]
}
# y_3t is serially correlated and the error is serially correlated
# For this d.g.p. E[y3] = 1/(1-0.6) = 2.5 so initialize y3 = 2.5
y3 <- numeric(n)
y3[1] = 2.5
for( t in 2:n ) {
    y3[t] <- 1 + 0.6*y3[t-1] + 2*x[t] + u[t]
}
# Create variables lagged one period using package dplyr
library(dplyr)
y2lag <- lag(y2,n=1)
head(cbind(y2,y2lag))    # Check
y3lag <- lag(y3,n=1)
summary(y3lag)

# Declare data as time series data so can use acf
# setobs 1 1 --time-series
# Correlograms
acf(e, plot=FALSE, lag.max=10)
acf(u, plot=FALSE, lag.max=10)
acf(y1, plot=FALSE, lag.max=10)
acf(y2, plot=FALSE, lag.max=10)
acf(y3, plot=FALSE, lag.max=10)

# For heteroskedastic-robust and HAC-robust 
library(jtools)
library(sandwich)
# Regressions with heteroskedastic-robust standard errors
# y_1t with serially correlated error
ols.y1 <- lm(y1 ~ x)
u1hat = resid(ols.y1)
acf(u1hat, plot=FALSE, lag.max=10)
# Default standard errors
summ(ols.y1, digits=4)
# Heteroskedastic-robust standard errors
summ(ols.y1, digits=4, robust = "HC1")
# Newey-west HAC-robust
HACvar <- NeweyWest(ols.y1,lag=10)
HACse <- diag(HACvar)^0.5
HACse
# y_2t is serially correlated but with i.i.d. error
ols.y2 <- lm(y2 ~ y2lag+x, na.action=na.omit)
u2hat = resid(ols.y2)
acf(u2hat, plot=FALSE, lag.max=10)
# Heteroskedastic-robust results
summ(ols.y2, digits=4, robust = "HC1")
# Newey-west HAC-robust
HACvar <- NeweyWest(ols.y2,lag=10)
HACse <- diag(HACvar)^0.5
HACse
# y_3t is serially correlated and the error is serially correlated
ols.y3 <- lm(y3 ~ y3lag+x, na.action=na.omit)
u3hat = resid(ols.y3)
acf(u3hat, plot=FALSE, lag.max=10)
# Heteroskedastic-robust results
summ(ols.y3, digits=4, robust = "HC1")
# Newey-west HAC-robust
HACvar <- NeweyWest(ols.y3,lag=10)
HACse <- diag(HACvar)^0.5
HACse

# The following tries to drop the first observation manually
# Create data frame
gen.data <- data.frame(t,e,u,x,y1,y2,y3,y2lag,y3lag)
summary(gen.data)
head(gen.data)
# Drop first observation
new.data <- gen.data[2:100,]
head(new.data)
summary(new.data)
ols.y3alt <- lm(y3 ~ y3lag+x, data=new.data)
summ(ols.y3alt, digits=3, robust = "HC1")
summ(ols.y3, digits=3, robust = "HC1")

#### 16.7 EXAMPLE: DEMOCRACY AND GROWTH 

# Read in data
library(foreign)
data.DEMOCRACY = read.dta(file = "AED_DEMOCRACY.DTA")
attach(data.DEMOCRACY)
summary(data.DEMOCRACY)

# Table 16.1
table161vars = c("democracy", "growth", "constraint", "indcent", "catholic", 
    "muslim", "protestant", "other")
summary(data.DEMOCRACY[table161vars])

cor(cbind(correlate, democracy, growth, constraint, indcent, catholic, muslim, protestant, other))

# Bivariate regression
ols.bivariate = lm(democracy ~ growth)
summ(ols.bivariate, digits=3, robust = "HC1")

# Figure 16.1
plot(growth, democracy, xlab="Change in Democracy", 
    ylab="Change in Log GDP per capita", 
     main="Democracy and Growth, 1500-2000", pch=19)
abline(ols.bivariate)

# Multiple regression
ols.multiple = lm(democracy ~ growth+constraint+indcent+catholic+muslim+protestant)
summ(ols.multiple, digits=3, robust = "HC1")

#### 16.8 DIAGNOSTICS

yhat = predict(ols.multiple)
uhat = resid(ols.multiple)

# Figure 16.2 using olsrr package
library(olsrr)
# Actual versus fitted
ols_plot_obs_fit(ols.multiple) 
# Residual versus fitted
ols_plot_resid_fit(ols.multiple) 

# Figure 16.2 - Manually
# Figure 16.2 - Panel A   Actual vs. Fitted
plot(yhat, democracy, xlab="Predicted value of y", ylab="Actual value of y", 
    main="Actual vs. Fitted", pch=19)
ols.actvsfitted = lm(democracy ~ yhat)
abline(ols.actvsfitted)
lines(lowess(yhat, democracy), lty=3)
# Figure 16.2 - Panel B  Residual vs. Fitted
plot(uhat, democracy, xlab="Predicted value of y", ylab="OLS Residual", 
    main="Residual vs. Fitted", pch=19)
ols.residvsfitted = lm(democracy ~ uhat)
abline(ols.residvsfitted)
abline(ols.multiple)
lines(lowess(uhat, democracy), lty=3)

# Figure 16.3 using olsrr package for all regressors
# Residual versus Regressor
# Not available
# Figure 16.3 - Panel B  Component plus residual plot
ols_plot_comp_plus_resid(ols.multiple)
# Figure 16.3 - Panel C  Added variable plot
ols_plot_added_variable(ols.multiple)

# Figure 16.3 done manually for a single regressor growth
# Figure 16.3 - Panel A  Residual versus Regressor
plot(growth, uhat, xlab="Growth regressor", ylab="Democracy Residual", 
    main="Residual versus Regressor", pch=19)
abline(h=0)
lines(lowess(growth, uhat), lty=3)
# Figure 16.3 - Panel B  Component plus residual plot
bgrowth=summary(ols.multiple)$coefficients["growth",1]
prgrowth = bgrowth*growth + uhat
ols.compplusres = lm(prgrowth ~ growth)
plot(growth, prgrowth, xlab="Growth regressor", ylab="Dem Res + .049*Growth", 
    main="Component Plus Residual", pch=19)
abline(ols.compplusres)
lines(lowess(growth, prgrowth), lty=3)
# Figure 16.3 - Panel C  Added variable plot done manually
# Drop growth from regression model
ols.nogrowth = lm(democracy ~ constraint+indcent+catholic+muslim+protestant)
uhat1democ = resid(ols.nogrowth)
# Growth is dependent variable
ols.growth = lm(growth ~ constraint+indcent+catholic+muslim+protestant)
uhat1growth = resid(ols.growth)
ols.addedvar = lm(uhat1democ ~ uhat1growth)
plot(uhat1growth, uhat1democ, xlab="Growth regressor", ylab="Democracy Partial Residual", 
    main="Added Variable", pch=19)
abline(ols.addedvar)
lines(lowess(uhat1growth, uhat1democ), lty=3)

## Influential Observations
# library(olsrr)
ols.multiple = lm(democracy ~ growth+constraint+indcent+catholic+muslim+protestant)

# DFITS
# Plot
ols_plot_dffits(ols.multiple)
# List the threshold and large DFITS
dfits = ols_plot_dffits(ols.multiple, print_plot= FALSE)
print(dfits$threshold)
print(dfits$outliers)
summary(dfits$outliers)

# DFBETAS - Separate plots for each regressor
ols_plot_dfbetas(ols.multiple)
dfbetas = ols_plot_dfbetas(ols.multiple, print_plot= FALSE)

########## CLOSE OUTPUT

txtStop()
