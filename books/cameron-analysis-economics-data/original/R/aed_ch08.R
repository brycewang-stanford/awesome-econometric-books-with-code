# aed08.R March 2021 For R

########## OVERVIEW OF aed08.R ##########
    
# R Program 
# copyright C 2021 by A. Colin Cameron
# Used for "Analysis of Economics Data: AN Introduction to Econometrics"
# by A. Colin Cameron (2021) 

# To run you need file
#   AED_HEALTH2009.DTA
#   AED_CAPM.DTA
#   AED_GDPUNEMPLOY.DTA

# in your directory

########## SETUP ##########
    
# Clear the workspace
rm(list=ls())  

# Install any packages used
install.packages("TeachingDemos") # For output file
install.packages("foreign")       # To read in Stata version 12 or earlier dataset
install.packages("sandwich")      # For robust standard errors
install.packages("jtools")        # For nicer regression output 

# Create a log file with commands and results - requires package TeachingDemos
library(TeachingDemos)
txtStart("Chapter 8.txt")

############
    
# This R program covers Chapter 8 of "Analysis of Economics Data"
#  8.1 HEALTH OUTCOMES ACROSS COUNTRIES
#  8.2 HEALTH EXPENDITURES ACROSS COUNTRIES
#  8.3 CAPM MODEL
#  8.4 OUTPUT AND UMEMPLOYMENT IN THE U.S.

########## DATA DESCRIPTION

# Several datasets used

########## 8.1 HEALTH OUTCOMES ACROSS COUNTRIES

# Read in the Stata data set - requires package foreignl
library(foreign)
data.HEALTH2009 = read.dta(file = "AED_HEALTH2009.DTA")
attach(data.HEALTH2009)
summary(data.HEALTH2009)
head(data.HEALTH2009)

# Table 8.1
table81vars = c("hlthpc", "lifeexp", "infmort")
summary(data.HEALTH2009[table81vars])

# Key regression
ols.lifeexp = lm(lifeexp ~ hlthpc)
summary(ols.lifeexp)

# Nicer output
library(jtools)
summ(ols.lifeexp, digits=3, confint = TRUE) 

# Figure 8.1 Panel A
plot(hlthpc, lifeexp, xlab="Health Spending per capita (in $)", 
     ylab="Life Expectancy (in years)", pch=19, main="Life Expectancy")
abline(ols.lifeexp)
legend(1.5, 8, c("Actual",  "Fitted"), lty=c(-1,1), pch=c(19,-1), bty="o")

## Infant mortality

# Key regression
ols.infmort = lm(infmort ~ hlthpc)
summary(ols.infmort)

# Nicer output
library(jtools)
summ(ols.infmort, digits=3, confint = TRUE) 

# Figure 8.2 Panel B
plot(hlthpc, infmort, xlab="Health Spending per capita (in $)", 
     ylab="Infant Mortality per 100 births", pch=19, main="Infant Mortality")
abline(ols.infmort)
legend(1.5, 8, c("Actual",  "Fitted"), lty=c(-1,1), pch=c(19,-1), bty="o")

# Heteroscedastic-robust standard errors
# Assumes package sandwich is installed
# and package jtools is installed and library(jtools)
summ(ols.lifeexp, digits=3, robust = "HC1")
summ(ols.infmort, digits=3, confint = TRUE, robust = "HC1")

############ 8.2 HEALTH EXPENDITURES ACROSS COUNTRIES

# Same data as preceding 

# Table 8.2
table82vars = c("gdppc", "hlthpc")
summary(data.HEALTH2009[table82vars])

# Key regression
ols.hlthpc = lm(hlthpc ~ gdppc)
summary(ols.hlthpc)

# Nicer output
# Assumes package sandwich is installed
# and package jtools is installed and library(jtools)
library(jtools)
summ(ols.hlthpc, digits=3, confint = TRUE) 

# Figure 8.2 Panel A
plot(hlthpc, gdppc, xlab="GDP per capita (in $)", 
     ylab="Health Spending per capita (in $)", pch=19, main="Linear Model")
abline(ols.hlthpc)
legend(1.5, 8, c("Actual",  "Fitted"), lty=c(-1,1), pch=c(19,-1), bty="o")

# Drop USA and Luxembourg for Figure 8,2
# This works for summary statistic
with(data.HEALTH2009[(data.HEALTH2009$code!="LUX") & (data.HEALTH2009$code!="USA"),],
    summary(hlthpc) )
# But does not wrok for OLS
with(data.HEALTH2009[(data.HEALTH2009$code!="LUX") & (data.HEALTH2009$code!="USA"),],
     ols.hlthpc2 <- lm(hlthpc ~ gdppc))
summary(ols.hlthpc2)

# Figure 8.2 Panel B - I can get scatterplot but do not have line
with(data.HEALTH2009[(data.HEALTH2009$code!="LUX") & (data.HEALTH2009$code!="USA"),],
     plot(hlthpc, gdppc, xlab="GDP per capita (in $)", 
     ylab="Health Spending per capita (in $)", pch=19, main="Drop USA and Luxembourg") )
# abline(hpcgdppc2))
     
# Heteroskedastic-robust standard errors
# Assumes package sandwich is installed
# and package jtools is installed and library(jtools)
summ(ols.hlthpc, digits=3, robust = "HC1")
summ(ols.hlthpc, digits=3, confint = TRUE, robust = "HC1")

#########  8.3 CAPM MODEL 

# Read in the data
rm(list=ls()) 
library(foreign)
data.CAPM = read.dta(file = "AED_CAPM.DTA")
attach(data.CAPM)
summary(data.CAPM)
head(data.CAPM)

# Date begins with month 280 in may 1983

# Table 8.3
table83vars = c("rm", "rf", "rko", "rtgt", "rwmt", "rm_rf", 
    "rko_rf", "rtgt_rf", "rwmt_rf")
summary(data.CAPM[table83vars])

# Figure 8.3 panel A 
# for readability use only the last 20% of data in the first panel
# This begins with observation 285 which is monthly date = 565
# Figure 2.11 - Panel A
with(data.CAPM[date>=565,], 
    plot(date, rko_rf, xlab="Month", ylab="Excess returns", 
    main="Excess returns over time", type="l", lty=1))
points(date, rm_rf, type="l", lty=2)

# Key regression
ols.capm = lm(rko_rf ~ rm_rf)
summary(ols.capm)
# Nicer output
library(jtools)
summ(ols.capm, digits=4) 

# Figure 8.3 Panel B
plot(rm_rf, rko_rf, xlab="Market excess return", 
    ylab="Coca Cola excess return", pch=19, main="Coca Cola versus Market")
abline(ols.capm)
legend(1.5, 8, c("Actual",  "Fitted"), lty=c(-1,1), pch=c(19,-1), bty="o")

# Heteroscedastic-robust standard errors
# Assumes package sandwich is installed
# and package jtools is installed and library(jtools)
summ(ols.capm, digits=3, robust = "HC1")

########## 8.4 OUTPUT AND UMEMPLOYMENT IN THE U.S.

# Read in the data
rm(list=ls()) 
library(foreign)
data.GDPUNEMPLOY = read.dta(file = "AED_GDPUNEMPLOY.DTA")
attach(data.GDPUNEMPLOY)
summary(data.GDPUNEMPLOY)
head(data.GDPUNEMPLOY)

# Table 8.4
table84vars = c("rgdpgrowth", "uratechange")
summary(data.GDPUNEMPLOY[table84vars])

# Key regression
ols.okun = lm(rgdpgrowth ~ uratechange)
summary(ols.okun)
# Nicer output
library(jtools)
summ(ols.okun, digits=3) 

# Figure 8.4 Panel A
plot(uratechange, rgdpgrowth, xlab="Change in unemployment rate", 
     ylab="Percentage change in real GDP", pch=19, main="Scatterplot of data")
abline(ols.okun)
legend(1.5, 8, c("Actual",  "Fitted"), lty=c(-1,1), pch=c(19,-1), bty="o")

# Get predictions
pgrowth = predict(ols.okun)

# Figure 8.4 Panel B
plot(year, rgdpgrowth, xlab="Year", ylab="Percentage change in real GDP", 
          main="Real GDP Change over Time", type="l", lty=1)
points(year, pgrowth, type="l", lty=2)

# Heteroscedastic-robust standard errors
# Assumes package sandwich is installed
# and package jtools is installed and library(jtools)
summ(ols.okun, digits=3, robust = "HC1")

########## CLOSE OUTPUT

txtStop()
