# aed06.R March 2021 For R

########## OVERVIEW OF aed06.R ##########
    
# R Program 
# copyright C 2021 by A. Colin Cameron
# Used for "Analysis of Economics Data: AN Introduction to Econometrics"
# by A. Colin Cameron (2021) 

# To run you need file
#   AED_GENERATEDDATA.DTA
#   AED_GENERATEDREGRESSION.DTA
#   AED_CENSUSREGRESSIONSDTA

# in your directory

########## SETUP ##########
    
# Clear the workspace
rm(list=ls())  

# Install any packages used
# Install any packages used
install.packages("TeachingDemos") # For output file
install.packages("foreign")       # To read in Stata version 12 or earlier dataset

# Create a log file with commands and results - requires package TeachingDemos
library(TeachingDemos)
txtStart("Chapter 6.txt")

############
    
# This R program covers Chapter 6 of "Analysis of Economics Data"
#  6.1 POPULATION AND SAMPLE
#  6.2 EXAMPLES OF SAMPLING FROM A POPULATION
#  6.3 PROPERTIES OF THE LEAST SQUARES ESTIMATOR
#  6.4 ESTIMATORS OF MODEL PARAMETERS

########## DATA DESCRIPTION

# Two datasets are generated
#* The third comes from analysis of the 1880 U.S. Census

####  6.1 POPULATION AND SAMPLE

# Figure 6.1 for error versus residual - uses no data

####  6.2 EXAMPLES OF SAMPLING FROM A POPULATION

# Read in the Stata data set - requires package foreignl
library(foreign)
data.GENERATEDDATA = read.dta(file = "AED_GENERATEDDATA.DTA")

# Allow variables in database to be accessed simply by giving names
attach(data.GENERATEDDATA)

# Summarize the data set
summary(data.GENERATEDDATA)

# Table 6.1
head(data.GENERATEDDATA)

# Figure 6.2: panel A
olsEyx <- lm(Eygivenx ~ x)
summary(olsEyx)
plot(x, y, xlab="Regressor x", ylab="Dependent variable y", pch=19, main="Population line E[y|x]=1+2x")
abline(olsEyx)
legend(1.5, 8, c("Actual",  "Fitted"), lty=c(-1,1), pch=c(19,-1), bty="o")

# Way to directly write Figure 6.2 panel A to file
png("aed06fig2.png")
plot(x, y, xlab="Regressor x", ylab="Dependent variable y", pch=19, main="Population line E[y|x]=1+2x")
abline(olsEyx)
legend(1.5, 8, c("Actual",  "Fitted"), lty=c(-1,1), pch=c(19,-1), bty="o")y="o")
dev.off()

# Figure 6.2: panel B
olsyx <- lm(y ~ x)
summary(olsyx)
plot(x, y, xlab="Regressor x", ylab="Dependent variable y",pch=19, main = "Regression line yhat=2.81+1.05x" )
abline(olsyx)
legend(1.5, 8, c("Actual",  "Fitted"), lty=c(-1,1), pch=c(19,-1), bty="o")

# Three regressions from the same model
rm(list=ls())
set.seed(12345)
u = runif(30,min=0,max=1)
x1 = rnorm(30,3,1)
u1 = rnorm(30,0,2)
y1 = 1 + 2*x1 + u1
x2 = rnorm(30,3,1)
u2 = rnorm(30,0,2)
y2 = 1 + 2*x2 + u2
x3 = rnorm(30,3,1)
u3 = rnorm(30,0,2)
y3 = 1 + 2*x3 + u3
ols1 <- lm(y1 ~ x1)
summary(ols1)
ols2 <- lm(y2 ~ x2)
summary(ols2)
ols3 <- lm(y3 ~ x3)
summary(ols3)

# Figure 6.3 - three panels
plot(x1, y1, pch=19, main = "Sample 1" )
abline(ols1)
plot(x2, y2, pch=19, main = "Sample 1" )
abline(ols2)
plot(x3, y3, pch=19, main = "Sample 1" )
abline(ols3)

# Generated data: results of regression on 400 samples of size 30

# Read in the Stata data set - requires package foreignl
library(foreign)
data.GENERATEDREGRESSIONS = read.dta(file = "AED_GENERATEDREGRESSIONS.DTA")
attach(data.GENERATEDREGRESSIONS)
summary(data.GENERATEDREGRESSIONS)
head(data.GENERATEDREGRESSIONS)

# Figure 6.4: Panel A
hist(slope, freq=FALSE, xlab="slope", main="Generated data: 400 slopes")
lines(density(slope)) 

# Figure 6.4: Panel B
hist(intercept, prob=TRUE, xlab="intercept", main="Generated data: 400 intercepts")
lines(density(intercept))

# Census data: results of regression on 400 samples of size 120
library(foreign)
data.CENSUSREGRESSIONS = read.dta(file = "AED_CENSUSREGRESSIONS.DTA")
attach(data.CENSUSREGRESSIONS)
summary(data.CENSUSREGRESSIONS)
head(data.CENSUSREGRESSIONS)

# Figure 6.5: Panel A
hist(slope, freq=FALSE, xlab="slope", main="Census data: 400 slopes")
lines(density(slope)) 

# Figure 6.5: Panel B
hist(intercept, prob=TRUE, xlab="intercept", main="Census data: 400 intercepts")
lines(density(intercept))

########## CLOSE OUTPUT

txtStop()
