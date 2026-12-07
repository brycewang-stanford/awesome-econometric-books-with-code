# aed01.R February 2021 For R

########## OVERVIEW OF aed01.R ##########
    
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
install.packages("TeachingDemos") # For output file
install.packages("foreign")       # To read in Stata version 12 or earlier dataset

# Create a log file with commands and results - requires package TeachingDemos
library(TeachingDemos)
txtStart("Chapter 1.txt")

############ OVERVIEW OF aed_ch01.R  #########
    
* This R program does analysis for Chapter 1
*  1.3 REGRESSION ANALYSIS

########## DATA DESCRIPTION

# House sale price for 29 houses in Central Davis in 1999
#     29 observations on 9 variables 

###### 1.3 REGRESSION ANALYSIS

# Read in the Stata data set - requires package foreign
# install
library(foreign)
data.HOUSE = read.dta(file = "AED_HOUSE.DTA")

# Allow variables in database to be accessed simply by giving names
attach(data.HOUSE)

# Summarize the data set
summary(data.HOUSE)

# Fit the regression line
ols <- lm(price ~ size)

# Figure 1.1
plot(size, price, xlab="House size in square feet", ylab="House sale price in dollars",pch=19)
abline(ols)
legend(2400, 270000, c("Actual",  "Fitted"), lty=c(-1,1), pch=c(19,-1), bty="o")

# Way to directly write Figure 1.1 to file
png("aed01fig1.png")
plot(price, size, xlab="House size in square feet", ylab="House sale price in dollars",pch=19)
abline(ols)
legend(2400, 270000, c("Actual",  "Fitted"), lty=c(-1,1), pch=c(19,-1), bty="o")
dev.off()

########## CLOSE OUTPUT

txtStop()
