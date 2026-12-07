# aed05.R February 20211 For R

########## OVERVIEW OF aed05.R ##########
    
# R Program 
# copyright C 2021 by A. Colin Cameron
# Used for "Analysis of Economics Data: AN Introduction to Econometrics"
# by A. Colin Cameron (2021) 

# To run you need file
#   AED_HOUSE.DTA
# in your directory

########## SETUP ##########
    
# Clear the workspace
rm(list=ls())  

# Install any packages used
# Install any packages used
install.packages("TeachingDemos") # For output file
install.packages("foreign")       # To read in Stata version 12 or earlier dataset
install.packages("KernSmooth")    # For nonparametric local linear regression

# Create a log file with commands and results - requires package TeachingDemos
library(TeachingDemos)
txtStart("Chapter 5.txt")

############
    
# This R program covers Chapter 5 of "Analysis of Economics Data"
#  5.1 EXAMPLE: HOUSE PRICE AND SIZE
#  5.2 TWO-WAY TABULATION
#  5.3 TWOWAY SCATTER PLOT
#  5.4 SAMPLE CORRELATION
#  5.5 REGRESSION LINE
#  5.6 MEASRURES OF MODEL FIT
#  5.7 COMPUTER OUTPUT FOLLOWING REGRESSION
#  5.8 PREDICTION AND OUTLYING OBSERVATIONS
#  5.9 REGRESSION AND CORRELATION
#  5.10 CAUSATION
#  5.11 NONPARAMETRIC REGRESSION

########## DATA DESCRIPTION

# House sale price for 29 houses in Central Davis in 1999
#     29 observations on 9 variables 

####  5.1 EXAMPLE: HOUSE PRICE AND SIZE

# Read in the Stata data set - requires package foreign
# install
library(foreign)
data.HOUSE = read.dta(file = "AED_HOUSE.DTA")

# Allow variables in database to be accessed simply by giving names
attach(data.HOUSE)

# Summarize the data set
summary(data.HOUSE)

# Table 5.1

data.HOUSE

# Table 5.2

summary(price)
quantile(price)
mean(price)

summary(size)
quantile(size)
mean(size)

#### 5.2 TWO-WAY TABULATION

# Create categorical variables

pricerange = price
pricerange = ifelse(price<249999, 1, 2)

sizerange = size
for (i in 1:length(sizerange)) {
    if (size[i] >= 2400) {
        sizerange[i] = 3
    }
    else if ((size[i] >= 1800)&(size[i] <= 2399)) {
        sizerange[i] = 2
    }
    else {
        sizerange[i] = 1
    }
}
# Table 5.3

table(pricerange,sizerange)

# Table 5.4 - with expected frequencies

table(pricerange,sizerange)          ### SEE IF YOU'D LIKE TO CHANGE THIS COMMAND

# Note: we can use the prop.table() and margin.table() commands for getting the sum over rows or columns

####  5.3 TWOWAY SCATTER PLOT

# Figure 5.1 First panel
plot(size, price, xlab="House size in square feet", ylab="House sale price in dollars", pch=19)

# Way to directly write Figure 5.1 first panel to file
png("aed05fig1.png")
plot(size, price, xlab="House size in square feet", ylab="House sale price in dollars", pch=19)
dev.off()

####  5.4 CORRELATION

# Figure 5.1 Second panel

# Simple version

plot(size, price, xlab="House size in square feet", ylab="House sale price in dollars", pch=19)
abline(253910, 0)
abline(v = 1883)

# Covariance 

cov(data.HOUSE[,1:2])
cov(price,size)

# Correlation coefficient

cor(data.HOUSE[,1:2])

# Plot of four cases of correlation using generated data

# Clear the workspace
rm(list=ls())

# Set the seed number
set.seed(12345)

# Generate random data
x = rnorm(30,3,1)
u1 = rnorm(30,0,0.8)
y1 = 3 + x +u1
u2 = rnorm(30,0,2)
y2 = 3 + x + u2
y3 = 5 + u2
y4 = 10 - x - u2

cor(cbind(x,y1,y2,y3,y4))   
# NOTE: RESUTLS DIFFER FROM TEXT. 
# R USES A DIFFERNT  RANDOM NUMBER GENERATOR TO STATA

# Figure 5.2 - four separate panels

plot(x,y1,pch=19)
legend(3.6,5.5, "r=.78", box.lwd=0)
dev.copy(png,'aed05fig2grapha.png')
dev.off()

plot(x,y2,pch=19)
legend(3.6,4.5, "r=.54", box.lwd=0)
dev.copy(png,'aed05fig2graphb.png')
dev.off()

plot(x,y3,pch=19)
legend(3.6,4.2, "r=.07", box.lwd=0)
dev.copy(png,'aed05fig2graphc.png')
dev.off()

plot(x,y4,pch=19)
legend(3.6,12, "r=-.54", box.lwd=0)
dev.copy(png,'aed05fig2graphd.png')
dev.off()

# Figure 5.2 - panels combined

par(mfrow=c(2,2))

plot(x,y1,pch=19)
legend(3.6,5.5, "r=.78", box.lwd=0)
plot(x,y2,pch=19)
legend(3.6,4.5, "r=.54", box.lwd=0)
plot(x,y3,pch=19)
legend(3.6,4.3, "r=.07", box.lwd=0)
plot(x,y4,pch=19)
legend(3.6,12, "r=-.54", box.lwd=0)

dev.copy(png,'aed05fig2.png')
dev.off()
dev.copy(png,'aed05fig2.wmf')
dev.off()
dev.copy(png,'aed05fig2.eps')
dev.off()

par(mfrow = c(1,1))

####  5.5 REGRESSION

# Return to house price data

# Clear the workspace
rm(list=ls())

# Following already done earlier
# library(foreign)
# data.HOUSE = read.dta(file = "AED_HOUSE.DTA")
# attach(data.HOUSE)

# Linear regression

ols = lm(price~size)
summary(ols)

# Figure 5.3
# Illustration created by a word processor.

# Figure 5.4 

# Simple version
plot(size,price, xlab="House size in square feet", ylab="House sale price in dollars",pch=19)
abline(ols)
legend(2400, 270000, c("Actual",  "Fitted"), lty=c(-1,1), pch=c(19,-1), bty="o")
# legend gives x and then y point for left hand corner of legend
# lty is line type (01 is blank for actual and 1 is solid fitted line
# pch is point shape and 16 is sold circle
# bty is box type "o" (the default) and "n" for none.

# Intercept-only regression compared to the sample mean

ols.1 = lm(price~1)
summary(ols.1)
mean(price)

####  5.6 MEASURES OF MODEL FIT

# Clear the workspace
rm(list=ls())

x = 1:5

# Generate random data
set.seed(123456)
epsilon = rnorm(5,0,2)
y = 1 + 2*x + epsilon
cbind(x, epsilon, y)
summary(y)
ols.2 = lm(y~x)
summary(ols.2)
py = predict(ols.2)
resid = y - py    # ALTERNATIVELY resid = resid(ols.2)
cbind(x, epsilon, y, py, resid)

# The data obtained were 
#         x     epsilon      y        py      resid 
#         1  1.6674663  4.667466  2.736739  1.9307278
#         2 -0.5520955  4.447904  5.376855 -0.9289502
#         3 -0.7100037  6.289996  8.016971 -1.7269744
#         4  0.1749748  9.174975 10.657087 -1.4821119
#         5  4.5045115 15.504511 13.297203  2.2073086
    
# AGAIN: THIS DATA IS DIFFERENT THAN THE ONE IN STATA, 
# DUE TO DIFFERENT RANDOM NUMBER GENERATOR

# Figure 5.5 - Panels A and B

# Simple version 
plot(x,y,pch=17)
abline(8.017, 0)
# The average of y is 8.017
plot(x,py,pch=19)
abline(8.017, 0)
# The average of y is 8.017

####  5.7 COMPUTER OUTPUT FOLLOWING OLS REGRESSION

# Nothing

####  5.8 PREDICTION AND OUTLYING OBSERVATIONS

rm(list=ls())
# Following already done earlier
# library(foreign)
# data.HOUSE = read.dta(file = "AED_HOUSE.DTA")
# attach(data.HOUSE)

ols = lm(price~size)
predict(ols, data.frame(size = 2000))

####  5.9 REGRESSION AND CORRELATION

# Nothing

####  5.10 CAUSATION

attach(data.HOUSE)

# Reverse regression
reverse = lm(size~price)
summary(reverse)

####  5.11 COMPUTATIONs FOR CORRELATION AND REGRESSION

# Create artificial data
rm(list=ls())
x = 1:5
y = c(1,2,2,2,3)
cbind(x,y)

# Hand calculations - see text

# Check hand calculations

ols.3 = lm(y~x)
summary(ols.3)

cor(cbind(x,y)[,1:2])     # NOTE: SLIGHTLY DIFFERENT NUMBERS HERE
cor(x,y)^2

# Figure 5.5
# Simple version
plot(x,y, xlab="x", ylab="y", pch=19)
abline(ols.3)
legend(1.0, 3.0, c("Actual",  "Fitted"), lty=c(-1,1), pch=c(19,-1), bty="o")

####  5.12 NONPARAMETRIC REGRESSION

ols = lm(price~size)
summary(ols)

# Solid line is OLS
# Dotted line is Lowess
# Dashed line is local constant with normal kernel

plot(size,price, xlab="House size in sq. feet", ylab="House sale price in $",pch=19)
abline(ols)
lines(lowess(size,price), lty=3)
lines(ksmooth(size,price, "normal", bandwidth = 1000), lty=2)

# For local linear use kernsmooth package and locpoly command
library(KernSmooth)
plot(size,price, xlab="House size in sq. feet", ylab="House sale price in $",pch=19)
abline(ols)
lines(lowess(size,price), lty=3)
lines(locpoly(size, price, bandwidth = 2000, kernel=epan), lty=2)

########## CLOSE OUTPUT

txtStop()
