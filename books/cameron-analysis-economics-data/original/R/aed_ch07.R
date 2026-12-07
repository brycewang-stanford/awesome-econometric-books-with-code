# aed07.R March 2021 For R

########## OVERVIEW OF aed07.R ##########
    
# R Program 
# copyright C 2021 by A. Colin Cameron
# Used for "Analysis of Economics Data: AN Introduction to Econometrics"
# by A. Colin Cameron (2021) 

# To run you need file
#   AED_HOUSE.DTA
#   AED_REALGDPPC

# in your directory

########## SETUP ##########
    
# Clear the workspace
rm(list=ls())  

# Install any packages used
# Install any packages used
install.packages("TeachingDemos") # For output file
install.packages("foreign")       # To read in Stata version 12 or earlier dataset
install.packages("MASS")          # For confidence intervals
install.packages("lmtest")        # For confidence intervals
install.packages("car")           # For hypothesis tests
install.packages("sandwich")      # For robust standard errors
install.packages("jtools")        # For nicer regression output 

# Create a log file with commands and results - requires package TeachingDemos
library(TeachingDemos)
txtStart("Chapter 7.txt")

############
    
# This R program covers Chapter 7 of "Analysis of Economics Data"
#   7.1 EXAMPLE: HOUSE PRICE AND SIZE
#   7.2 THE T STATISTIC
#   7.3 CONFIDENCE INTERVALS
#   7.4 TESTS OF STATISTICAL SIGNIFICANCE
#   7.5 TWO-SIDED HYPOTHESIS TESTS
#   7.6 ONE-SIDED DIRECTIONAL HYPOTHESIS TESTS
#   7.7 ROBUST STANDARD ERRORS

########## DATA DESCRIPTION

# House sale price for 29 houses in Central Davis in 1999
#     29 observations on 9 variables 

#### 7.1 EXAMPLE: HOUSE PRICE AND SIZE

# Read in the Stata data set - requires package foreign
library(foreign)
data.HOUSE = read.dta(file = "AED_HOUSE.DTA")

# Allow variables in database to be accessed simply by giving names
attach(data.HOUSE)

# Summarize the data set
summary(data.HOUSE)
head(data.HOUSE)

# Table 7.1
ols <- lm(price ~ size)
summary(ols)

# For confidence interval use confint funcion in MASS package
library(MASS) 
confint(ols)

# Nicer output
library(jtools)
summ(ols, digits=3) 
# Nicer output with confidence interval
summ(ols, digits=3, confint = TRUE) 

#### 7.3 CONFIDENCE INTERVALS

# Previous calculated manually

# coefficients[2,1] is b for 2nd regressor (after the intercept) 
# coefficients[2,2] is se for 2nd regressor (after the intercept) 
# Here that is size
# And more easily can use the variable name 
# So coefficients["size",1]

coef=summary(ols)$coefficients["size",1]
sterror=summary(ols)$coefficients["size",2]
N = length(price)
cbind(coef,sterror,N)
coef + c(-1,1)*stderror*qt(0.975, N-2)

# Example with artifical data
x = c(1, 2, 3, 4, 5)
y = c(1, 2, 2, 2, 3)
olsxy = lm(y ~ x)
summary(olsxy)
coef=summary(olsxy)$coefficients["x",1]
sterror=summary(olsxy)$coefficients["x",2]
N = length("x")
cbind(coef,sterror,N)
coef + c(-1,1)*stderror*qt(0.975, N-2)

#### 7.4 TESTS OF STATISTICAL SIGNIFICNACE

# Read in the Stata data set - requires package foreignl
library(foreign)
data.HOUSE = read.dta(file = "AED_HOUSE.DTA")
attach(data.HOUSE)
summary(data.HOUSE)
head(data.HOUSE)

ols <- lm(price ~ size)
summary(ols)

##### 7.5 TWO-SIDED HYPOTHESIS TESTS

ols <- lm(price ~ size)
summary(ols)

robvar <- vcovHC(model1.ols, type = "HC1")
# For individual tests and CI's use coeftest and coefci in package lmtest 
library(lmtest)
coeftest(ols)
coefci(ols)

# Two-sided Test that slope coefficient of size = 90 manually
coef=summary(ols)$coefficients["size",1]
sterror=summary(ols)$coefficients["size",2]
cbind(coef,sterror)
N = length(size)
t = (coef - 90)/sterror
p = 2*(1-pt(abs(t),N-2))
tcrit = qt(.975,N-2)
print("t statistic, p-value, critical value")
cbind(t, p, tcrit)

# Two-sided Test that slope = 90 using linearHypothesis in car
library(car)
linearHypothesis(ols,c("size=90"))

#### 7.6 ONE-SIDED HYPOTHESIS TESTS

# Use previous test
# Halve the two-sided p-value provided  
# t>0 for an upper one-tailed alternative
# t<0 for a lower one-tailed alternative

####  7.7 ROBUST STANDARD ERRORS

# Heteroskedastic robust
ols <- lm(price ~ size)
summary(ols)

library(sandwich)
robvar <- vcovHC(ols, type = "HC1")
coefci(ols, vcov = robvar)
coeftest(ols, vcov = robvar)

########## CLOSE OUTPUT

txtStop()
