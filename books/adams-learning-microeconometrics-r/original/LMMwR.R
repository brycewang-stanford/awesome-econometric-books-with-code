# ---- First Day
x <- read.csv("minimum wage.csv", as.is = TRUE)

# ---- First Day
lm1 <- lm(x$Unemployment.Rate ~ x$Minimum.Wage)

# ---- First Day
summary(lm1)[4]

# ---- First Day
a1 <- (15-7.25)*lm1$coefficients[2]
a1/mean(x$Unemployment.Rate)

# ---- Second Day
plot(x$Minimum.Wage, x$Unemployment.Rate)

# ---- Using the Console
print("Hello R World")

# ---- Using the Console
a <- "Chris"  # or write your own name
print(paste("Welcome",a,"to R World",sep=" "))

# ---- A Basic Script
# Chris.R

# ---- A Basic Script
# Chris.R   
 
# Import data
x <- read.csv("minimum wage.csv", as.is = TRUE)
# the data can be imported from here: 
# https://sites.google.com/view/microeconometricswithr/
# table-of-contents
 
# Summarize the data
summary(x)

# ---- A Basic Script
# Run OLS
lm1 <- lm(Unemployment.Rate ~ Minimum.Wage, data = x)
summary(lm1)[4]

# ---- A Basic Script
# the 4th element provides a nice table.

# ---- Simulation of the Causal Effect
# Create a simulated data set set.seed(123456789)
# use to get the exact same answer each time the code is run. 
N <- 100
# Set N to 100, to represent the number of observations.\
a <- 2 
b <- 3 
# model parameters of interest \# Note the use of \<- to mean "assign". 
x <- runif(N)
# create a vector where the observed characteristic, x,\
# is drawn from a uniform distribution. 
u <- rnorm(N)
# create a vector where the unobserved characteristic, \# u is drawn from a standard normal distribution. 
y <- a + b*x + u 
# create a vector y \#* allows a single number to be multiplied through \# the whole vector \# + allows a single number to be added to the whole vector \# or for two vectors of the same length to be added together.

# ---- Simulation of the Causal Effect
plot(x,y)  # creates a simple plot
abline(a = 2,b = 3)  # adds a linear function to the plot.
# a - intercept, b - slope.

# ---- Averaging to Estimate the Causal Effect}
mean(y[x > 0.95]) - mean(y[x < 0.05])

# ---- Averaging to Estimate the Causal Effect}
# mean takes an average \# the logical expression inside the square brackets # creates an index for the elements of y where the logical \# expression in x holds.

# ---- Algebraic OLS Estimator in R
b_hat <- (mean(y) - 2)/mean(x) 
b_hat

# ---- Multiplying Matrices in R
x1 = x[1:5] 
# only include the first 5 elements 
X1 = cbind(1,x1) 
# create a matrix with a columns of 1s \# cbind means column bind - 
# it joins columns of the same length together. 
# It returns a "matrix-like" object. 
# Predict value of y using the model 
X1%*%c(2,3)

# ---- Multiplying Matrices in R
# See how we can add and multiply vectors and numbers in R. \# In R %*% represents standard matrix multiplication. \# Note that R automatically assumes c(2,3) is a column vector \# Compare to the true values 
y[1:5]

# ---- Matrix Estimator of OLS in R
X <- cbind(1,x) 
# remember the column of 1's

# ---- Matrix Estimator of OLS in R
A <- matrix(c(1:6),nrow=3) 
# creates a 3 x 2 matrix. 
A

# ---- Matrix Estimator of OLS in R
# See how R numbers elements of the matrix. 
t(A)

# ---- Matrix Estimator of OLS in R
# transpose of matrix A 
t(A)%*%A

# ---- Matrix Estimator of OLS in R
# matrix multiplication of the transpose by itself

# ---- Matrix Estimator of OLS in R
t(X)%*%X

# ---- Matrix Estimator of OLS in R
solve(t(X)%*%X)

# ---- Matrix Estimator of OLS in R
# solves for the matrix inverse.

# ---- Matrix Estimator of OLS in R
beta_hat <- solve(t(X)%*%X)%*%t(X)%*%y 
beta_hat

# ---- Matrix Estimator of OLS in R
solve(t(X)%*%X)%*%t(X)%*%u

# ---- Estimating Least Squares in R
optimize(function(b) sum((y - 2 - b*x)^2), c(-10,10))$minimum

# ---- Estimating Least Squares in R
# optimize() is used when there is one variable. 
# note that the function can be defined on the fly 
# $minimum presents one of the outcomes from optimize()

# ---- Estimating Least Squares in R
(mean(x*y) - 2*mean(x))/mean(x*x)

# ---- The lm() Function
data1 <- as.data.frame(cbind(y,x)) 
# creates a data.frame() object which will be used in the 
# next section. 
lm1 <- lm(y ~ x) 
# lm creates a linear model object 
length(lm1) # reports the number of elements of the list object

# ---- The lm() Function
names(lm1) # reports the names of the elements

# ---- The lm() Function
lm1$coefficients

# ---- The lm() Function
# reports the coefficient estimates 
# $ can be used to call a particular element from the list. 
# lm1[1] reports the same thing. 
t(beta_hat) # results from the matrix algebra.

# ---- Data Simulations
set.seed(123456789) 
K <- 1000 
a <- 2 
b <- 3 
sim_res <- matrix(NA,K,2) 
# creates a 1000 x 2 matrix filled with NAs. 
# NA denotes a missing number in R. 
# I prefer using NA rather than an actual number like 0. 
# It is better to create the object to be filled 
# prior to running the loop.
# This means that R has the object in memory. 
# This simple step makes loops in R run a lot faster. 
for (k in 1:K) { # the "for loop" starts at 1 and moves to K
  x <- runif(N) 
  u <- rnorm(N, mean = 0, sd = 2)
  y <- a + b*x + u 
  sim_res[k,] <- lm(y ~ x)$coefficients 
  # inputs the coefficients from simulated data into the 
  # kth row of the matrix. 
  # print(k) 
  # remove the hash to keep track of the loop 
  } 
colnames(sim_res) <- c("Est of a", "Est of b") 
# labels the columns of the matrix.

# ---- Data Simulations
require(knitr)

# ---- Data Simulations
# summary produces a standard summary of the matrix.
sum_tab <- summary(sim_res)
rownames(sum_tab) <- NULL  # no row names.
# NULL creates an empty object in R.
kable(sum_tab)

# ---- Bootstrap in R
set.seed(123456789) 
K <- 1000 
bs_mat <- matrix(NA,K,2) 
for (k in 1:K) { 
  index_k <- round(runif(N,min=1,max=N)) 
  # creates a pseudo-random sample. 
  # draws N elements uniformly between 1 and N. 
  # rounds all the elements to the nearest integer. 
  data_k <- data1[index_k,] 
  bs_mat[k,] <- lm(y ~ x, data=data_k)$coefficients 
  # print(k) 
  } 
tab_res <- matrix(NA,2,4) 
tab_res[,1] <- colMeans(bs_mat)
# calculates the mean for each column of the matrix. 
# inputs into the first column of the results matrix.
tab_res[,2] <- apply(bs_mat, 2, sd) 
# a method for having the function sd to act on each 
# column of the matrix. Dimension 2 is the columns. 
# sd calculates the standard deviation. 
tab_res[,3] <- quantile(bs_mat[,1],c(0.025,0.975)) 
# calculates quantiles of the column at 2.5% and 97.5%.
tab_res[,4] <- quantile(bs_mat[,2],c(0.025,0.975)) 
colnames(tab_res) <- c("Mean", "SD", "2.5%", "97.5%") 
rownames(tab_res) <- c("Est of a","Est of b") 
# labels the rows of the matrix.

# ---- Bootstrap in R
kable(tab_res)

# ---- Standard Errors
kable(summary(lm1)[4])

# ---- NLSM Data
x <- read.csv("nls.csv", as.is=TRUE) 
# I follow the convention of defining any data set as x 
# (or possibly y or z). 
# I set the working directory to the one where my main 
# script is saved, which is the same place as the data.
# Sessions -> Set Working Directory -> Source File Location 
# It is important to add "as.is = TRUE", 
# otherwise R may change your variables into "factors" 
# which is confusing and leads to errors. 
# factors can be useful when you want to instantly create 
# a large number of dummy variables from a single variable.
# However, it can make things confusing if you don't realize 
# what R is doing. 
x$wage76 <- as.numeric(x$wage76)

# ---- NLSM Data
x$lwage76 <- as.numeric(x$lwage76)

# ---- NLSM Data
# changes format from string to number. 
# "el wage 76" where "el" is for "log" 
# Logging helps make OLS work better. This is because wages 
# have a skewed distribution, and log of wages do not. 
x1 <- x[is.na(x$lwage76)==0,] 
# creates a new data set \# with missing values removed 
# is.na() determines missing value elements ("NA"s)

# ---- Plotting Returns to Schooling
lm1 <- lm(lwage76 ~ ed76, data=x1)
plot(x1$ed76,x1$lwage76, xlab="Years of Education", 
     ylab="Log Wages (1976)")
# plot allows us to label the charts
abline(a=lm1$coefficients[1],b=lm1$coefficients[2],lwd=3)

# ---- Estimating Returns to Schooling
kable(summary(lm1)[4])

# ---- Estimating Returns to Schooling
exp(log(mean(x1$wage76)) + lm1$coefficients[2])/mean(x1$wage76)

# ---- Simulation with Multiple Explanatory Variables
set.seed(123456789)
N <- 1000
a <- 2
b <- 3
c <- 4
u_x <- rnorm(N)
alpha <- 0
x <- x1 <- (1 - alpha)*runif(N) + alpha*u_x
w <- w1 <- (1 - alpha)*runif(N) + alpha*u_x
u <- rnorm(N)
y <- a + b*x + c*w + u
lm1 <- lm(y ~ x)
lm2 <- lm(y ~ x + w)

# ---- Simulation with Multiple Explanatory Variables
alpha <- 0.5
x <- x2 <- (1 - alpha)*runif(N) + alpha*u_x
w <- w2 <- (1 - alpha)*runif(N) + alpha*u_x
y <- a + b*x + c*w + u
lm3 <- lm(y ~ x)
lm4 <- lm(y ~ x + w)

# ---- Simulation with Multiple Explanatory Variables
alpha <- 0.95
x <- x3 <- (1 - alpha)*runif(N) + alpha*u_x
w <- w3 <- (1 - alpha)*runif(N) + alpha*u_x
y <- a + b*x + c*w + u
lm5 <- lm(y ~ x)
lm6 <- lm(y ~ x + w)

# ---- Matrix Algebra of Short Regression
cov(x1,w1)  # calculates the covariance between x1 and w1

# ---- Matrix Algebra of Short Regression
cov(x2,w2)

# ---- Matrix Algebra of Short Regression
t(x1)%*%w1/N

# ---- Matrix Algebra of Short Regression
# this corresponds to the linear algebra above
t(x2)%*%w2/N

# ---- Matrix Algebra of Short Regression
# it measures the correlation between the Xs and Ws.

# ---- Understanding Multicollinearity with R
X2 <- cbind(1,x3,w3)
solve(t(X2)%*%X2)%*%t(X2)%*%u

# ---- Understanding Multicollinearity with R
mean(u)

# ---- Understanding Multicollinearity with R
cov(x3,u)  # calculates the covariace between two variables

# ---- Understanding Multicollinearity with R
cov(w3,u)

# ---- Understanding Multicollinearity with R
t(X2)%*%u/N

# ---- Understanding Multicollinearity with R
1/det(t(X2)%*%X2)

# ---- Understanding Multicollinearity with R
# calculates the reciprocal of the determinant of the matrix.

# ---- NLSM Data
x <- read.csv("nls.csv",as.is=TRUE) 
x$wage76 <- as.numeric(x$wage76)

# ---- NLSM Data
x$lwage76 <- as.numeric(x$lwage76)

# ---- NLSM Data
x1 <- x[is.na(x$lwage76)==0,] 
x1$exp <- x1$age76 - x1$ed76 - 6 # working years after school
x1$exp2 <- (x1$exp^2)/100 
# experienced squared divided by 100

# ---- OLS Estimates of Returns to Schooling
lm1 <- lm(lwage76 ~ ed76, data=x1)
lm2 <- lm(lwage76 ~ ed76 + exp + exp2, data=x1)
lm3 <- lm(lwage76 ~ ed76 + exp + exp2 + black + reg76r, 
          data=x1)
lm4 <- lm(lwage76 ~ ed76 + exp + exp2 + black + reg76r +
            smsa76r + smsa66r + reg662 + reg663 + reg664 +
            reg665 + reg666 + reg667 + reg668 + reg669, 
          data=x1)
# reg76 refers to living in the south in 1976
# smsa refers to whether they are urban or rural in 1976.
# reg refers to region of the US - North, South, West etc.
# 66 refers to 1966.

# ---- Simulation of Dual Path Model
set.seed(123456789)  
N <- 50
a <- 1
b <- 0
c <- 3
d <- 4
x <- round(runif(N)) # creates a vector of 0s and 1s
w <- runif(N) + d*x
u <- rnorm(N)
y <- a + b*x + c*w + u

# ---- Simulation of Dual Path Model
e_hat <- lm(y ~ x)$coef[2]
# element 2 is the slope coefficient of interest.
c_hat <- lm(y ~ w)$coef[2]
d_hat <- lm(w ~ x)$coef[2]
# Estimate of b
e_hat - c_hat*d_hat

# ---- Dual Path Estimator Versus Long Regression
set.seed(123456789)
b_mat <- matrix(NA,100,3)
for (i in 1:100) {  
  x <- round(runif(N))
  w <- runif(N) + d*x
  u <- rnorm(N)
  y <- a + b*x + c*w + u
  lm2_temp <- summary(lm(y ~ x + w))
  # summary provides more useful information about the object
  # the coefficients object (item 4) provides additional
  # information about the coefficient estimates.
  b_mat[i,1] <- lm2_temp[[4]][2]  
  # The 4th item in the list is the results vector.  
  # The second item in that vector is the coefficient on R.
  b_mat[i,2] <- lm2_temp[[4]][8]  
  # the 8th item is the T-stat on the coefficient on R.
  b_mat[i,3] <- 
    lm(y ~ x)$coef[2] - lm(w ~ x)$coef[2]*lm(y ~ w)$coef[2] 
  # print(i)
}
colnames(b_mat) <- 
  c("Standard Est","T-Stat of Standard","Proposed Est")

# ---- Dual Path Estimator in R
X <- cbind(1,x)
W <- cbind(1,w)
beta_tilde_hat <- solve(t(X)%*%X)%*%t(X)%*%y 
Delta_hat <- solve(t(X)%*%X)%*%t(X)%*%W
gamma_hat <- solve(t(W)%*%W)%*%t(W)%*%y
beta_tilde_hat - Delta_hat%*%gamma_hat

# ---- Boston HMDA Data
x <- read.csv("hmda_aer.csv", as.is = TRUE) 
x$deny <- ifelse(x$s7==3,1,NA)
# ifelse considers the truth of the first element.  If it is 
# true then it does the next element, if it is false it does
# the final element.
# You should be careful and make sure that you don't 
# accidentally misclassify an observation.  
# For example, classifying "NA" as 0.
# Note that == is used in logical statments for equal to.
x$deny <- ifelse(x$s7==1 | x$s7==2,0,x$deny)
# In logical statements | means "or" and & means "and".
# The variable names refer to survey questions.  
# See codebook.
x$black <- x$s13==3 # we can also create a dummy by using 
# true/false statement.

# ---- Estimating the Direct Effect
x$lwage <- NA
x[x$s31a>0 & x$s31a<999999,]$lwage <- 
  log(x[x$s31a>0 & x$s31a<999999,]$s31a)
# another way to make sure that NAs are not misclassified.
# See the codebook for missing data codes.
x$mhist <- x$s42
x$chist <- x$s43
x$phist <- x$s44
x$emp <- x$s25a
x$emp <- ifelse(x$emp>1000,NA,x$emp)

# ---- Estimating the Direct Effect
Y1 <- x$deny
X1 <- cbind(1,x$black)
W1 <- cbind(1,x$lwage,x$chist,x$mhist,x$phist,x$emp)
index <- is.na(rowSums(cbind(Y1,X1,W1)))==0 
# this removes missing values.
X2 <- X1[index,]
Y2 <- Y1[index]
W2 <- W1[index,]
beta_tilde_hat <- solve(t(X2)%*%X2)%*%t(X2)%*%Y2 
Delta_hat <- solve(t(X2)%*%X2)%*%t(X2)%*%W2
gamma_hat <- solve(t(W2)%*%W2)%*%t(W2)%*%Y2
beta_tilde_hat - Delta_hat%*%gamma_hat

# ---- Adding in More Variables
x$married <- x$s23a=="M"  
x$dr <- ifelse(x$s45>999999,NA,x$s45)
x$clines <- ifelse(x$s41>999999,NA,x$s41)
x$male <- x$s15==1
x$suff <- ifelse(x$s11>999999,NA,x$s11)
x$assets <- ifelse(x$s35>999999,NA,x$s35)
x$s6 <- ifelse(x$s6>999999,NA,x$s6)
x$s50 <- ifelse(x$s50>999999,NA,x$s50)
x$s33 <- ifelse(x$s33>999999,NA,x$s33)
x$lr <- x$s6/x$s50
x$pr <- x$s33/x$s50
x$coap <- x$s16==4
x$school <- ifelse(x$school>999999,NA,x$school)
x$s57 <- ifelse(x$s57>999999,NA,x$s57)
x$s48 <- ifelse(x$s48>999999,NA,x$s48)
x$s39 <- ifelse(x$s39>999999,NA,x$s39)
x$chval <- ifelse(x$chval>999999,NA,x$chval)
x$s20 <- ifelse(x$s20>999999,NA,x$s20)
x$lwage_coap <- NA
x[x$s31c>0 & x$s31c < 999999,]$lwage_coap <- 
  log(x[x$s31c>0 & x$s31c < 999999,]$s31c)
x$lwage_coap2 <- ifelse(x$coap==1,x$lwage_coap,0)
x$male_coap <- x$s16==1

# ---- Adding in More Variables
W1 <- cbind(1,x$lwage,x$chist,x$mhist,x$phist,x$emp,
            x$emp^2,x$married,x$dr,x$clines,x$male,
            x$suff,x$assets,x$lr,x$pr,x$coap,x$s20,
            x$s24a,x$s27a,x$s39,x$s48,x$s53,x$s55,x$s56,
            x$s57,x$chval,x$school,x$bd,x$mi,x$old,
            x$vr,x$uria,x$netw,x$dnotown,x$dprop,
            x$lwage_coap2,x$lr^2,x$pr^2,x$clines^2,x$rtdum)
# x$rtdum measures the racial make up of the neighborhood.
index <- is.na(rowSums(cbind(Y1,X1,W1)))==0 
X2 <- X1[index,]
Y2 <- Y1[index]
W2 <- W1[index,]

# ---- Bootstrap Dual Path Estimator in R
set.seed(123456789)
K <- 1000
bs_mat <- matrix(NA,K,2)
for (k in 1:K) {
  index_k <- round(runif(length(Y2),min=1,max=length(Y2)))
  Y3 <- Y2[index_k]
  X3 <- X2[index_k,]
  W3 <- W2[index_k,]
  beta_tilde_hat <- solve(t(X3)%*%X3)%*%t(X3)%*%Y3
  Delta_hat <- solve(t(X3)%*%X3)%*%t(X3)%*%W3
  gamma_hat <- solve(t(W3)%*%W3)%*%t(W3)%*%Y3
  bs_mat[k,] <- beta_tilde_hat - Delta_hat%*%gamma_hat
  # print(k)
}
tab_res <- matrix(NA,2,4)
tab_res[,1] <- colMeans(bs_mat)
tab_res[,2] <- apply(bs_mat, 2, sd)
tab_res[1,3:4] <- quantile(bs_mat[,1], c(0.025,0.975))
# first row, third and fourth column.
tab_res[2,3:4] <- quantile(bs_mat[,2], c(0.025,0.975))
colnames(tab_res) <- c("Estimate", "SD", "2.5%", "97.5%")
rownames(tab_res) <- c("intercept","direct effect")

# ---- Bootstrap Dual Path Estimator in R
kable(tab_res)

# ---- Simulation of Impossible Data
set.seed(123456789)
N <- 200
a <- 2
b <- rnorm(N,mean=2,sd=3)
# this creates variation in the slope with an average 
# effect of 2.
x0 <- rep(0,N) # creates a vector of zeros
x1 <- rep(1,N)
u <- rnorm(N)
y <- a + b*cbind(x0,x1) + u
# y is a matrix, [a + u, a + b + u]
# rep creates a vector by repeating the first number by the
# amount of the second number.

# ---- Simulation of Impossible Data
par(mfrow=c(2,1)) # creates a simple panel plot
par(mar=c(2,4,0.5,0.5))  # adjusts margins between plots.
plot(density(y[,1]),type="l",lwd=4,xlim=range(y),
     ylab="density",main="")
lines(density(y[,2]),lwd=2)
abline(v=colMeans(y),lwd=c(4,2))
legend("topright",c("No College","College"),lwd=3,lty=c(1,2))
plot(ecdf(y[,1]), xlim=range(y),main="",do.points=FALSE,
     lwd=4,xlab="y")
lines(ecdf(y[,2]),lwd=2,do.points=FALSE) 
# ecdf empirical cumulative distribution function.

# ---- Distribution of the Treatment Effect
par(mfrow=c(2,1)) # creates a simple panel plot
par(mar=c(2,4,0.5,0.5))  # adjusts margins between plots.
plot(density(y[,2]-y[,1]),type="l",lwd=3,main="")
abline(v=0,lty=2,lwd=3)
plot(ecdf(y[,2]-y[,1]),main="",do.points=FALSE,lwd=3,
     xlab="y")
abline(v=0,lty=2,lwd=3)

# ---- ATE and Its Derivation
# mean of the difference vs difference of the means
mean(y[,2]-y[,1]) == mean(y[,2]) - mean(y[,1])

# ---- ATE and Simulated Data
X <- runif(N) < 0.3 # treatment assignment
Y <- (1-X)*y[,1] + X*y[,2] # outcome conditional on treatment

# ---- ATE and Simulated Data
mean(Y[X==1]) - mean(Y[X==0])

# ---- Kolmogorov Bounds in R
FL <- function(b, y1, y0) {
  f <- function(x) -(mean(y1 < x) - mean(y0 < x - b))
  # note the negative sign as we are maximizing 
  # (Remember to put it back!)
  a <- optimize(f, c(min(y1,y0),max(y1,y0)))
  return(max(-a$objective,0))
}
FU <- function(b, y1, y0) {
  f <- function(x) mean(y1 < x) - mean(y0 < x - b)
  a <- optimize(f, c(min(y1,y0), max(y1,y0)))
  return(1 + min(a$objective,0))
}

# ---- Kolmogorov Bounds in R
K <- 50
min_diff <- min(y[,1]) - max(y[,2])
max_diff <- max(y[,1]) - min(y[,2])
del_diff <- (max_diff - min_diff)/K
y_K <- min_diff + c(1:K)*del_diff
plot(ecdf(y[,2] - y[,1]), do.points=FALSE,lwd=3,main="")
lines(y_K,sapply(y_K, function(x) FL(x,y[,2],y[,1])),
      lty=2,lwd=3)
lines(y_K,sapply(y_K, function(x) FU(x,y[,2],y[,1])),
      lty=3,lwd=3)
abline(v=0,lty=2,lwd=3)

# ---- Field Experiment Data
require(readstata13)

# ---- Field Experiment Data
# this data set was saved with Stata version 13.
x <- read.dta13("seedanalysis_011204_080404.dta")

# ---- Field Experiment Data
index_na <- is.na(rowSums(cbind(x$treatment,
                                x$balchange,x$marketing)))==0
x1 <- x[index_na,]
bal_0 <- x1[x1$treatment==0 & x1$marketing==0,]$balchange
bal_1 <- x1[x1$treatment==1 & x1$marketing==0,]$balchange
# we are just going to look at the people who did not receive
# the marketing information.
# These people are split between those that received 
# the account 
# (treatment = 1), and those that did not (treatment = 0).
# balchange - measure their balance changed in a year.
lbal_0 <- log(bal_0 + 2169)
lbal_1 <- log(bal_1 + 2169)
# the distribution of balances is very skewed.
mean(bal_1) - mean(bal_0)

# ---- Simulation of Manski Bounds
c <- 2
d <- 4
f <- -1
Z <- round(runif(N))
u_2 <- rnorm(N) 
xstar <- f + c*u + d*Z + u_2 
X <- xstar > 0 # treatment assignment
Y <- (1-X)*y[,1] + X*y[,2] # outcome conditional on treatment
mean(Y[X==1]) - mean(Y[X==0])

# ---- Natural Bounds with Simulated Data
PX1 = mean(X==1)
PX0 = mean(X==0)
EY_X1 = mean(Y[X==1])
EY_X0 = mean(Y[X==0])
minY = min(Y)
maxY = max(Y)

# ---- Natural Bounds with Simulated Data
# ATE upper bound
(EY_X1 - minY)*PX1 + (maxY - EY_X0)*PX0

# ---- Natural Bounds with Simulated Data
# ATE lower bound
(EY_X1 - maxY)*PX1 + (minY - EY_X0)*PX0

# ---- Exogenous Variation in Simulated Data
EY_X1Z1 = mean(Y[X==1 & Z==1])
EY_X1Z0 = mean(Y[X==1 & Z==0])
EY_X0Z1 = mean(Y[X==0 & Z==1])
EY_X0Z0 = mean(Y[X==0 & Z==0])
PX1_Z1 = mean(X[Z==1]==1)
PX1_Z0 = mean(X[Z==0]==1)
PX0_Z1 = mean(X[Z==1]==0)
PX0_Z0 = mean(X[Z==0]==0)

# ---- Exogenous Variation in Simulated Data
# ATE upper bound
min((EY_X1Z1 - minY)*PX1_Z1 + (maxY - EY_X0Z1)*PX0_Z1,
    (EY_X1Z0 - minY)*PX1_Z0 + (maxY - EY_X0Z0)*PX0_Z0)

# ---- Exogenous Variation in Simulated Data
# ATE lower bound
max((EY_X1Z1 - maxY)*PX1_Z1 + (minY - EY_X0Z1)*PX0_Z1,
    (EY_X1Z0 - maxY)*PX1_Z0 + (minY - EY_X0Z0)*PX0_Z0)

# ---- Bounds with Monotonicity in the Simulated Data
# ATE upper bound
(maxY - EY_X0)*PX0

# ---- Bounds with Monotonicity in the Simulated Data
# ATE lower bound
(EY_X1 - maxY)*PX1

# ---- Crime Data
library(foreign)
# the data is standard Stata format, the library foreign
# allows this data to be imported.
x <- read.dta("UpdatedStateLevelData-2010.dta")
Y <- X <- Z <- NULL
# the loop will create variables by adding to the vectors
for (i in 2:length(unique(x$state))) {
  # length measures the number of elements in the object.
  state = sort(unique(x$state))[i]
  # note the first state is "NA"
  X <- c(X,sum(x[x$state==state,]$shalll, na.rm = TRUE) > 0)
  # determines if a state has an RTC law at some point in time.
  # na.rm tells the function to ignore NAs
  Y <- c(Y,mean(x[x$state==state & x$year > 1990,]$rataga, 
                na.rm = TRUE))
  # determines the average rate of aggrevated assualt for the
  # state post 1990.
  Z <- c(Z,mean(x[x$state==state & x$year > 1990,]$area, 
                na.rm = TRUE) > 53960)
  # determines the physical area of the state
  # Small state = 0, large stage = 1
  # print(i)  
}

# ---- ATE of RTC Laws under Unconfoundedness
EY_X1 <- mean(Y[X==1])
EY_X0 <- mean(Y[X==0])
EY_X1 - EY_X0

# ---- Natural Bounds on ATE of RTC Laws
PX0 <- mean(X==0)
PX1 <- mean(X==1)
minY <- 0
maxY <- 100000
# ATE upper bound
(EY_X1 - minY)*PX1 + (maxY - EY_X0)*PX0

# ---- Natural Bounds on ATE of RTC Laws
# ATE lower bound
(EY_X1 - maxY)*PX1 + (minY - EY_X0)*PX0

# ---- Natural Bounds on ATE of RTC Laws
minY <- min(Y)
maxY <- max(Y)
# ATE upper bound
(EY_X1 - minY)*PX1 + (maxY - EY_X0)*PX0

# ---- Natural Bounds on ATE of RTC Laws
# ATE lower bound
(EY_X1 - maxY)*PX1 + (minY - EY_X0)*PX0

# ---- Bounds on ATE of RTC Laws with Exogenous Variation
PX1_Z1 <- mean(X[Z==1]==1)
PX1_Z0 <- mean(X[Z==0]==1)
PX0_Z1 <- mean(X[Z==1]==0)
PX0_Z0 <- mean(X[Z==0]==0)
EY_X1Z1 <- mean(Y[X==1 & Z==1])
EY_X1Z0 <- mean(Y[X==1 & Z==0])
EY_X0Z1 <- mean(Y[X==0 & Z==1])
EY_X0Z0 <- mean(Y[X==0 & Z==0])
# ATE upper bound
min((EY_X1Z1 - minY)*PX1_Z1 + (maxY - EY_X0Z1)*PX0_Z1,
    (EY_X1Z0 - minY)*PX1_Z0 + (maxY - EY_X0Z0)*PX0_Z0)

# ---- Bounds on ATE of RTC Laws with Exogenous Variation
# ATE lower bound
max((EY_X1Z1 - maxY)*PX1_Z1 + (minY - EY_X0Z1)*PX0_Z1,
    (EY_X1Z0 - maxY)*PX1_Z0 + (minY - EY_X0Z0)*PX0_Z0)

# ---- Bounds on ATE of RTC Laws with Monotonicity
# ATE upper bound
(EY_X1 - minY)*PX1

# ---- Bounds on ATE of RTC Laws with Monotonicity
# ATE lower bound
(minY - EY_X0)*PX0

# ---- Simulating Demand
set.seed(123456789)
N <- 1000
u <- sort(rnorm(N, mean=1, sd=3))

# ---- Simulating Demand
p <- 2
mean(u - p > 0) # estimated probability

# ---- Simulating Demand
1 - pnorm(p, mean=1, sd=3) # true probability

# ---- Revealing Demand
p <- runif(9,min=-10,max=10)
# 9 points between -10, 10.
s <- matrix(NA,length(p),1)  # share of market buying A.
for (i in 1:length(p)) {
  s[i,1] <- mean(u - p[i] > 0)
  #print(i)
}

# ---- Revealing Demand
plot(1-ecdf(u)(u),u, type="l",lwd=3,lty=1,col=1, 
     xlab="s", ylab="p", xlim=c(0,1))
# ecdf(a)(a) presents the estimated probabilities of a.
lines(sort(s),p[order(s)], type="l", lwd=3,lty=2)
legend("bottomleft",c("True","Est"),lwd=3,lty=c(1:2))

# ---- Simulating Discrete Choice
set.seed(123456789)
N <- 100
a <- 2
b <- -3
u <- rnorm(N)
x <- runif(N)
ystar <- a + b*x + u
y <- ystar > 0
lm1 <- lm(y ~ x)

# ---- Binomial Likelihood
set.seed(123456789)
N <- 100
p <- 0.367 # the true probability of Head.
Head <- runif(N) < p
mean(Head) # the observed frequency of Head.

# ---- Binomial Likelihood
factorial(5)/(factorial(3)*factorial(2))

# ---- Binomial Likelihood
choose(100, 34)*(0.5^100)

# ---- Binomial Likelihood in R
ll_function <- function(p, N, p_hat) {
  return(-((p_hat*N)*log(p) + (1 - p_hat)*N*log(1-p)))
  # Note the negative sign as optimize is a minimizer.
}
optimize(f = ll_function, interval=c(0,1), N = 100, p_hat=0.34)

# ---- Binomial Likelihood in R
p <- c(1:1000)/1000
log_lik <- sapply(p, function(x) lchoose(100,34) + 34*log(x) +
                 66*log(1-x))
# sapply is a quick way for R to apply a function to a set
# note that we have defined the function on the fly.

# ---- Maximum Likelihood OLS in R
f_ols <- function(para, y, X) {
  X <- cbind(1,X)
  N <- length(y)
  J <- dim(X)[2]
  sig <- exp(para[1])
  # Note that sig must be positive.  
  # The exponential function maps
  # from any real number to positive numbers.  
  # It allows the optimize to choose any value and 
  # transforms that number into a positive value.
  beta <- para[2:(J+1)]
  z <- (y - X%*%beta)/sig 
  log_lik <- -sum(log(dnorm(z)) - log(sig))
  return(log_lik)
  # remember we are minimizing.
}

# ---- Maximum Likelihood OLS in R
a1 <- optim(par=c(0,2,-3),fn=f_ols,y=ystar,X=x)
# optim takes in starting values with par, then the function
# used and then values that the function needs.
# we cheat by having it start at the true values.
# sig
exp(a1$par[1])

# ---- Maximum Likelihood OLS in R
# beta
a1$par[2:3]

# ---- Probit in R
f_probit <- function(beta, y, X) {
  X <- cbind(1,X)
  Xb <- X%*%beta
  log_lik <- (1 - y)*log(pnorm(-Xb)) + y*log(pnorm(Xb))
  return(-sum(log_lik))
}

optim(par=lm1$coefficients,fn=f_probit,y=y,X=x)$par

# ---- Generalized Linear Model
glm(y ~ x, family = binomial(link="probit"))$coefficients

# ---- Simulation with Probit and Logit Estimators
set.seed(123456789)
N <- 5000
XA <- cbind(1,matrix(runif(2*N),nrow=N))
XB <- cbind(1,matrix(runif(2*N),nrow=N))
# creates two product characteristic matrices
beta <- c(1,-2,3)

# ---- Simulation with Probit and Logit Estimators
# Probit
uA <- rnorm(N)
y <- XA%*%beta - XB%*%beta + uA > 0
glm1 <- glm(y ~ I(XA - XB), family = binomial(link="probit"))
# note that I() does math inside the glm() function.

# ---- Simulation with Probit and Logit Estimators
# Logit
uA <- log(rweibull(N, shape = 1))  
# gumbel or extreme value type 1
uB <- log(rweibull(N, shape = 1))
y <- (XA%*%beta - XB%*%beta) + (uA - uB) > 0
glm2 <- glm(y ~ I(XA - XB), family = binomial(link="logit"))

# ---- Multinomial Probit in R
f_biprobit <- function(para, Y, W1, W2, K = 10) {
  # K is a counter for the number of draws from the normal
  # distribution - more draws gives greater accuracy 
  # but slower computational times.
  # function setup
  set.seed(123456789)  # helps the optimizer work better.
  eps <- 1e-20  # used below to make sure the logs work.
  W1 <- cbind(1,W1)
  W2 <- cbind(1,W2)
  N <- dim(Y)[1]
  J <- dim(W1)[2]
  rho <- exp(para[1])/(1 + exp(para[1]))
  # the "sigmoid" function that keeps value between 0 and 1.
  # It assumes that the correlation is positive.
  beta <- para[2:(J+1)]
  # integration to find the probabilities
  u <- rnorm(K)
  p_00 <- p_10 <- rep(0, N)
  for (uk in u) {
    uk0 <- uk < -W1%*%beta
    p_00 <- p_00 + 
      uk0*pnorm((-W2%*%beta - rho*uk)/((1 - rho^2)^(.5)))
    p_10 <- p_10 + (1 - uk0)*pnorm(((W1 - W2)%*%beta + 
                            (1 - rho)*uk)/((1 - rho^2)^(.5)))
  }
  # determine the likelihood
  log_lik <- (Y[,1]==0 & Y[,2]==0)*log(p_00/K + eps) +
    (Y[,1]==1 & Y[,2]==0)*log(p_10/K + eps) +
    (Y[,1]==0 & Y[,2]==1)*log(1 - p_00/K - p_10/K + eps)
  return(-sum(log_lik))
}

# ---- Multinomial Logit in R
f_logit <- function(beta,Y,W1,W2) {
  eps <- 1e-20 # so we don't take log of zero.
  Y1 <- as.matrix(Y) 
  W1 <- as.matrix(cbind(1,W1))
  W2 <- as.matrix(cbind(1,W2))
  p_10 <- 
    exp(W1%*%beta)/(1 + exp(W1%*%beta) + exp(W2%*%beta))
  p_01 <- 
    exp(W2%*%beta)/(1 + exp(W1%*%beta) + exp(W2%*%beta))
  p_00 <- 1 - p_10 - p_01
  log_lik <- (Y[,1]==0 & Y[,2]==0)*log(p_00 + eps) +
    (Y[,1]==1 & Y[,2]==0)*log(p_10 + eps) +
    (Y[,1]==0 & Y[,2]==1)*log(p_01 + eps)
  return(-sum(log_lik))
}

# ---- Simulating Multinomial Choice
require(mvtnorm)

# ---- Simulating Multinomial Choice
# this package creates multivariate normal distributions
set.seed(123456789)
N <- 1000
mu <- c(0,0)
rho <- 0.1 # correlation parameter
Sig <- cbind(c(1,rho),c(rho,1))
u <- rmvnorm(N, mean = mu, sigma = Sig)
# relative unobserved characteristics of two choices
x1 <- matrix(runif(N*2), nrow=N)
x2 <- matrix(runif(N*2), nrow=N)
# relative observed characteristics of two choices.
a <- -1
b <- -3
c <- 4
U <- a + b*x1 + c*x2 + u
Y <- matrix(0, N, 2)
Y[,1] <- U[,1] > 0 & U[,1] > U[,2]
Y[,2] <- U[,2] > 0 & U[,2] > U[,1]
par1 <- c(log(rho),a,b,c)
a1 <- optim(par=par1, fn=f_biprobit,Y=Y,
            W1=cbind(x1[,1],x2[,1]),
            W2=cbind(x1[,2],x2[,2]),K=100,
            control = list(trace=0,maxit=1000))
par2 <- c(a,b,c)
b1 <- optim(par=par2, fn=f_logit,Y=Y,W1=cbind(x1[,1],x2[,1]),
            W2=cbind(x1[,2],x2[,2]),
            control = list(trace=0,maxit=1000))
a1$par[2:4]

# ---- Simulating Multinomial Choice
b1$par[1:3]

# ---- National Household Travel Survey
x <- read.csv("hhpub.csv", as.is = TRUE)
x$choice <- NA
x$choice <- ifelse(x$CAR==1,"car",x$choice)
x$choice <- ifelse(x$BUS==1,"bus",x$choice)
x$choice <- ifelse(x$TRAIN==1,"train",x$choice)
# Note that this overrules the previous choice.
x$car1 <- x$choice=="car"
x$train1 <- x$choice=="train"
# adjusting variables to account for missing.
x$home <- ifelse(x$HOMEOWN==1,1,NA)
x$home <- ifelse(x$HOMEOWN>1,0,x$home)
# home ownership
x$income <- ifelse(x$HHFAMINC > 0, x$HHFAMINC, NA)
# household income
x$density <- ifelse(x$HTPPOPDN==-9,NA,x$HTPPOPDN)/1000
# missing is -9.
# population density
# dividing by 1000 makes the reported results look nicer.
x$urban1 <- x$URBAN==1  # urban versus rural
y <- x[x$WRKCOUNT>0 & (x$MSACAT == 1 | x$MSACAT == 2),]
# limit to households that may commute and those that 
# live in some type of city.
y$rail <- y$RAIL == 1
# an MSA with rail
index_na <- is.na(rowSums(cbind(y$car1,y$train1,
                                y$home,y$HHSIZE,y$income,
                                y$urban1,y$density,y$MSACAT,
                                y$rail)))==0
y <- y[index_na,] # drop missing

# ---- National Household Travel Survey
vars <- c("car1","train1","home","HHSIZE","income",
          "urban1","density")
summ_tab <- matrix(NA,length(vars),2)
for (i in 1:length(vars)) {
  summ_tab[i,1] <- mean(y[y$rail==1,colnames(y)==vars[i]])
  summ_tab[i,2] <- mean(y[y$rail==0,colnames(y)==vars[i]])
}
row.names(summ_tab) <- vars
colnames(summ_tab) <- c("Rail","No Rail")

# ---- Demand for Cars
# Without Rail
y_nr <- y[y$rail == 0,]
glm_nr <- glm(car1 ~ home + HHSIZE + income + urban1 +
                density, data = y_nr, 
              family=binomial(link=logit))

# With Rail
y_r <- y[y$rail == 1,]
glm_r <- glm(car1 ~ home + HHSIZE + income + urban1 + 
               density, data = y_r, 
             family=binomial(link=logit))

# ---- Estimating Demand for Rail
X_r_car <- cbind(y_r$home, y_r$HHSIZE, y_r$income, 
                 y_r$urban1,0)
X_r_train <- cbind(0,0,0,0,y_r$density)
# train value is assumed to be determined by 
# population density.
Y1_r <- cbind(y_r$choice=="car",y_r$choice=="train")

# ---- Estimating Demand for Rail
par1 <- c(0,glm_r$coefficients)
a1 <- optim(par=par1,fn=f_biprobit,Y=Y1_r,W1=X_r_car,
            W2=X_r_train,K=100,control=list(trace=0,
                                            maxit=10000))
par2 <- glm_r$coefficients
a2 <- optim(par=par2,fn=f_logit,Y=Y1_r,W1=X_r_car,
            W2=X_r_train,control=list(trace=0,maxit=10000))

# ---- Predicting Demand for Rail
X_nr_car <- cbind(1,y_nr$home, y_nr$HHSIZE, y_nr$income,
                  y_nr$urban1,0)
X_nr_train <- cbind(1,0,0,0,0,y_nr$density)
# Probit estimate
set.seed(123456789)
rho <- exp(a1$par[1])/(1 + exp(a1$par[1]))
beta <- a1$par[2:length(a1$par)]
W1 <- X_nr_car
W2 <- X_nr_train
K1 = 100
u1 <- rnorm(K1)
p_00 <- p_10 <- rep(0, dim(W1)[1])
for (uk in u1) {
  uk0 <- uk < -W1%*%beta
  p_00 <- p_00 + 
    uk0*pnorm((-W2%*%beta - rho*uk)/((1 - rho^2)^(.5)))
  p_10 <- p_10 + 
    (1 - uk0)*pnorm(((W1 - W2)%*%beta +
                       (1 - rho)*uk)/((1 - rho^2)^(.5)))
}
p_train_pr <- (K1 - p_00 - p_10)/K1
mean(p_train_pr)

# ---- Predicting Demand for Rail
# Logit estimate
p_train_lg_top <- exp(X_nr_train%*%a2$par)
p_train_lg_bottom <- 1 + exp(X_nr_car%*%a2$par) + 
  exp(X_nr_train%*%a2$par)
p_train_lg <- p_train_lg_top/p_train_lg_bottom
mean(p_train_lg)

# ---- Simulation of Censored Data
set.seed(123456789)  
N <- 500
a <- 2
b <- -3
x <- runif(N)
u <- rnorm(N)
ystar <- a + b*x + u
y <- ifelse(ystar > 0, ystar, 0)
lm1 <- lm(y ~ x)
lm1$coefficients[2]

# ---- Simulation of Censored Data
lm(y[x < 0.6] ~ x[x < 0.6])$coef[2]

# ---- Simulation of Censored Data
length(y[x < 0.6])

# ---- Simulation of Censored Data
glm(y > 0 ~ x, family = binomial(link = "probit"))$coefficients

# ---- Tobit Estimator in R
f_tobit <- function(para, y, X) {
  X <- cbind(1,X)
  sig <- exp(para[1]) # use exp() to keep value positive.
  beta <- para[2:length(para)]
  is0 <- y == 0
  # indicator function for y = 0.
  z <- (y - X%*%beta)/sig
  log_lik <- -sum(is0*log(pnorm(z)) + 
                    (1 - is0)*(log(dnorm(z)) - log(sig)))
  # note the negative because we are minimizing.
  return(log_lik)
}

par1 <- c(0,lm1$coefficients)
a1 <- optim(par=par1,fn=f_tobit,y=y,X=x)
exp(a1$par[1])

# ---- Tobit Estimator in R
a1$par[2:length(a1$par)]

# ---- National Longitudinal Survey of Youth 1997
x <- read.csv("NLSY97_min.csv", as.is = TRUE)
x$wage <- 
  ifelse(x$CVC_HOURS_WK_YR_ALL.10 > 0 & x$YINC.1700 > 0, 
                 x$YINC.1700/x$CVC_HOURS_WK_YR_ALL.10,NA)
x$wage <- as.numeric(x$wage)
x$wage <- ifelse(x$wage < quantile(x$wage,0.90, 
                                   na.rm = TRUE), x$wage,NA) 
# topcode at the 90th percentile
# this done to remove unreasonably high measures of wages.
x$lwage <- ifelse(x$wage > 7.25, log(x$wage), 0)
# note the 0s are used as an indicator in the Tobit function.
x$ed <- ifelse(x$CV_HGC_EVER_EDT>0 & 
                 x$CV_HGC_EVER_EDT < 25,x$CV_HGC_EVER_EDT,NA)
# removed very high values of education.
x$exp <- 2010 - x$KEY.BDATE_Y - x$ed - 6
x$exp2 <- (x$exp^2)/100
# division makes the reported results nicer.
x$female <- x$KEY.SEX==2
x$black <- x$KEY.RACE_ETHNICITY==1
index_na <- is.na(rowSums(cbind(x$lwage,x$wage,x$ed,x$exp,
                                x$black,x$female)))==0
x1 <- x[index_na,]

# ---- Tobit Estimates
lm1 <- lm(lwage ~ ed + exp + exp2 + female + black, data=x1)
glm1 <- glm(lwage > 0 ~ ed + exp + exp2 + female + black, 
             data=x1, family=binomial(link="probit"))

# ---- Tobit Estimates
par1 <- c(0,glm1$coefficients)
a1 <- optim(par=par1,fn=f_tobit,y=x1$lwage,
            X=cbind(x1$ed,x1$exp,x1$exp2,x1$female,x1$black),
            control = list(trace=0,maxit=10000))
res_tab <- cbind(lm1$coefficients,glm1$coefficients,
                 a1$par[2:length(a1$par)])
res_tab <- rbind(res_tab,c(1,1,exp(a1$par[1])))
colnames(res_tab) <- c("OLS Est","Probit Est","Tobit Est")
rownames(res_tab) <- c("intercept","ed","exp","exp sq",
                       "female","black","sigma")

# ---- Simulation of a Selection Model
require(mvtnorm)
set.seed(123456789)  
N <- 100
a <- 6
b <- -3
c <- 4
d <- -5
x <- runif(N)
z <- runif(N)
mu <- c(0,0)
sig <- rbind(c(1,0.5),c(0.5,1))
u <- rmvnorm(N, mean=mu, sigma=sig)
# creates a matrix with two correlated random variables.
y <- ifelse(c + d*z + u[,1] > 0, a + b*x + u[,2], 0)
x1 <- x
y1 <- y
lm1 <- lm(y1 ~ x1)
x1 <- x[z < 0.6]
y1 <- y[z < 0.6]
lm2 <- lm(y1 ~ x1)
y1 <- y > 0
glm1 <- glm(y1 ~ z, family = binomial(link = "probit"))

# ---- Heckman Estimator in R
f_heckman <- function(par,y, X_in, Z_in = X_in) {
  # defaults to Z_in = X_in
  X <- cbind(1,X_in)
  Z <- cbind(1,Z_in)
  is0 <- y == 0 # indicator function
  rho <- exp(par[1])/(1 + exp(par[1]))
  # this is the sigmoid function
  # Note that in actual fact rho is between -1 and 1.
  beta <- par[2:(1+dim(X)[2])]
  gamma <- par[(2 + dim(X)[2]):length(par)]
  Xb <- X%*%beta
  Zg <- Z%*%gamma
  Zg_adj <- (Zg + rho*(y - Xb))/((1 - rho^2)^(.5))
  log_lik <- is0*log(pnorm(-Zg)) + 
    (1 - is0)*(log(pnorm(Zg_adj)) + 
                 log(dnorm(y - Xb)))
  return(-sum(log_lik))
}
par1 <- c(0,lm1$coefficients,glm1$coefficients)
a2 <- optim(par=par1,fn=f_heckman,y=y,X=x,Z=z)
# rho
exp(a2$par[1])/(1 + exp(a2$par[1]))

# ---- Heckman Estimator in R
# beta
a2$par[2:3]

# ---- Heckman Estimator in R
# gamma
a2$par[4:5]

# ---- NLSY97 Data
x <- read.csv("NLSY97_gender_book.csv")
x$wage <- 
  ifelse(x$CVC_HOURS_WK_YR_ALL.07_XRND > 0, 
         x$YINC.1700_2007/x$CVC_HOURS_WK_YR_ALL.07_XRND, 0)
x$lwage <- ifelse(x$wage > 1, log(x$wage), 0)
x$fulltime <- x$CVC_HOURS_WK_YR_ALL.07_XRND > 1750
x$lftwage <- ifelse(x$lwage > 0 & x$fulltime, x$lwage, 0)
x$female <- x$KEY_SEX_1997==2
x$black <- x$KEY_RACE_ETHNICITY_1997==1
x$age <- 2007 - x$KEY_BDATE_Y_1997
x$age2 <- x$age^2
x$college <-  x$CV_HIGHEST_DEGREE_0708_2007 >= 3
x$south <- x$CV_CENSUS_REGION_2007==3
x$urban <- x$CV_URBAN.RURAL_2007==1
x$msa <- x$CV_MSA_2007 > 1 & x$CV_MSA_2007 < 5
x$married <- x$CV_MARSTAT_COLLAPSED_2007==2
x$children <- x$CV_BIO_CHILD_HH_2007 > 0
index_na <- is.na(rowSums(cbind(x$black,x$lftwage,x$age,
                                x$msa, x$urban,x$south,
                                x$college,x$female,
                                x$married,x$children)))==0
x1 <- x[index_na,]
x1_f <- x1[x1$female,]
x1_m <- x1[!x1$female,]
# split by gender

# ---- NLSY97 Data
lm1 <- lm(lftwage ~ age + age2 + black + college +
            south + msa, data=x1_m)
lm2 <- lm(lftwage ~ age + age2 + black + college +
            south + msa, data=x1_f)
lm3 <- lm(lftwage ~ female + age + age2 + black + college +
            south + msa, data=x1)

# ---- Choosing To Work
glm1 <- glm(lftwage > 0 ~ college, data = x1_f)
glm2 <- glm(lftwage > 0 ~ college + south, data = x1_f)
glm3 <- glm(lftwage > 0 ~ college + south + married +
              children, data = x1_f)

# ---- Heckman Estimates of Gender Gap
x1$lftwage_norm <- 
  (x1$lftwage-mean(x1$lftwage))/sd(x1$lftwage)
x1$lftwage_norm3 <- ifelse(x1$lftwage==0,0,x1$lftwage_norm)
y1 <- x1$lftwage_norm3
X1 <- cbind(x1$age,x1$age2,x1$black,x1$college,
            x1$south,x1$msa)
Z1 <- cbind(x1$college,x1$south,x1$married,x1$children)
y1f <- y1[x1$female]
X1f <- X1[x1$female,]
Z1f <- Z1[x1$female,]
par1 <- c(0,lm2$coefficients,glm3$coefficients)
a2 <- optim(par=par1,fn=f_heckman,y=y1f,X=X1f,Z=Z1f,
            control = list(trace=0,maxit=10000))
y_adj <- cbind(1,X1f)%*%a2$par[2:8] + rnorm(dim(X1f)[1])
X1m <- X1[!x1$female,]
y_adj_m <- cbind(1,X1m)%*%a2$par[2:8] + rnorm(dim(X1m)[1])

# ---- NLSM Data
x <- read.csv("nls.csv",as.is=TRUE)  
x$lwage76 <- as.numeric(x$lwage76)

# ---- NLSM Data
x1 <- x[is.na(x$lwage76)==0,] 
x1$lwage76_norm <- 
  (x1$lwage76 - mean(x1$lwage76))/sd(x1$lwage76)
# norm log wages for Heckman model
x1$exp <- x1$age76 - x1$ed76 - 6 # working years after school
x1$exp2 <- (x1$exp^2)/100 
x1$college <- x1$ed76 > 12

# ---- College vs. No College
lm1c <- lm(lwage76_norm ~ exp + exp2 + black + reg76r +
             smsa76r, data=x1[x1$college,])
lm1nc <- lm(lwage76_norm ~ exp + exp2 + black + reg76r +
              smsa76r, data=x1[!x1$college,])

# ---- Choosing College
# Probit Estimate
glm1 <- glm(college ~ nearc4, 
            family = binomial(link = "probit"), data=x1)
glm2 <- glm(college ~ nearc4 + momdad14, 
            family = binomial(link = "probit"), data=x1)
glm3 <- glm(college ~ nearc4 + momdad14 + black + smsa66r, 
         family = binomial(link = "probit"),data=x1)
glm4 <- glm(college ~ nearc4 + momdad14 + black + smsa66r
          + reg662 + reg663 + reg664 + reg665 + reg666 +
            reg667 + reg668 + reg669, 
          family = binomial(link = "probit"), data=x1)

# ---- Heckman Estimates of Returns to Schooling
X1 <- cbind(x1$exp,x1$exp2,x1$black,x1$reg76r,x1$smsa76r)
Z1 <- cbind(x1$nearc4,x1$momdad14,x1$black,x1$smsa66r,
            x1$reg662,x1$reg663,x1$reg664,x1$reg665,
            x1$reg666,x1$reg667,x1$reg668,x1$reg669)

# College
y1c <- x1[x1$college,]$lwage76_norm
X1c <- X1[x1$college,]
Z1c <- Z1[x1$college,]

par1 <- c(0,lm1c$coefficients,glm4$coefficients)
a_coll <- optim(par=par1,fn=f_heckman,y=y1c,X=X1c,Z=Z1c,
            control = list(trace=0,maxit=100000))

# No college
y1nc <- -x1[!x1$college,]$lwage76_norm 
# negative in order to account for correlation in income 
# and no college.
X1nc <- X1[!x1$college,]
Z1nc <- Z1[!x1$college,]

par1 <- c(0,lm1nc$coefficients,-glm4$coefficients)
a_nocoll <- optim(par=par1,fn=f_heckman,y=y1nc,X=X1nc,Z=Z1nc,
            control = list(trace=0,maxit=100000))

# Predicted wages
mu1 <- c(0,0)
rho1 <- exp(a_coll$par[1])/(1 + exp(a_coll$par[1]))
sig1 <- cbind(c(1,rho1),c(rho1,1))
u1 <- rmvnorm(dim(x1)[1],mu1,sig1)
beta_c <- a_coll$par[2:length(lm1$coefficients+1)]
beta_nc <- a_nocoll$par[2:length(lm1$coefficients+1)]
x1$coll_y <- cbind(1,X1)%*%beta_c + u1[,1]
x1$nocoll_y <- -cbind(1,X1)%*%beta_nc + u1[,2]

# ---- Effect of College
mean(x1$coll_y - x1$nocoll_y)/4

# ---- Simulation of Hotelling Model
set.seed(123456789)
N <- 1000 # number of markets
beta = 0.25 # demand parameter
v <- 3 + rnorm(N) # quality (vertical) measure
cL <- 3 + rnorm(N)
cR <- 9 + rnorm(N)
# costs for both firms.
pL <- (v + 1 + beta*cR  + 2*beta*cL)/(3*beta)
pR <- (-v - 1 + beta*cL + 2*beta*cR)/(3*beta)
# price function for each firm.
xL <- (v + 1 - beta*pL + beta*pR)/2
# demand for firm L
index <- pL > 0 & pR > 0 & xL > 0 & xL < 1
cL1 <- cL[index]
cR1 <- cR[index]
pL1 <- pL[index]
pR1 <- pR[index]
xL1 <- xL[index]
v1 <- v[index]
# adjusting values to make things nice.

# ---- Cost Shifters
# Intent to Treat
lm1 <- lm(xL1 ~ I(cL1-cR1))
# First stage
lm2 <- lm(I(pL1-pR1) ~ I(cL1-cR1))
# IV estimate
lm1$coefficients[2]/lm2$coefficients[2]

# ---- Cost Shifters
X1 <- cbind(pL1,pR1)
Z1 <- cbind(cL1,cR1)
Y1 <- as.matrix(xL1)
tab_ols <- lm_iv(Y1,X1, Reps=500)
tab_iv <- lm_iv(Y1, X1, Z1, Reps = 500)
# using the function defined in chapter 3.
row.names(tab_iv) <- row.names(tab_ols) <- 
  c("intercept",colnames(X1))
tab_res <- cbind(tab_ols[,1:2],tab_iv[,1:2])
colnames(tab_res) <- 
  c("OLS coef","OLS sd","IV coef", "IV sd")

# ---- Cost Shifters
library(knitr)

kable(tab_res)

# ---- Demand Shifters
lm1 <- lm(pL1 ~ v1)
b1 <- lm1$coefficients[2]
beta <- 1/(3*b1)
-beta/2

# ---- Dominick’s Data for Cereal
x <- read.csv("dominicks.csv", as.is = TRUE)
p <- x$ozprice
x$fat <- x$fat/100
x$oz <- x$oz/100
x$sodium <- x$sodium/1000
x$carbo <- x$carbo/100
# changes the scale of the variables for presentation
W <- x[,colnames(x) %in% c("sig","fat","carbo","sodium",
                           "fiber", "oz","quaker","post",
                           "kellogg","age9", "hhlarge")]
# sig (sigma) refers to the adjusted measure of market share
# discussed above
# fat, carbo, sodium and fiber refer to cereal incredients
# oz is the size of the package (ounces)
# quaker, post and kellogg are dummies for major cereal brands
# age9 is a measure of children in the household
# hhlarge is a measure household size.

# ---- Instrument for Price of Cereal
Z <- cbind(x$income,x$fat,x$sodium,x$fiber,x$carbo,x$oz,
            x$age9,x$hhlarge,x$quaker,x$post,x$kellogg)
colnames(Z) <- colnames(W)
tab_ols <- lm_iv(p,W, Reps=300)
tab_iv <- lm_iv(p, W, Z, Reps = 300)
# using the IV function from Chapter 3
row.names(tab_iv) <- row.names(tab_ols) <- 
  c("intercept",colnames(W))
tab_res <- cbind(tab_ols[,1:2],tab_iv[,1:2])
colnames(tab_res) <- 
  c("OLS coef","OLS sd","IV coef", "IV sd")

# ---- Demand for Apple Cinnamon Cheerios
beta <- -1/(2*tab_iv[2]) # transformation into "demand"
gamma <- -tab_iv[,1]/beta  # transform gammas back.
gamma[2] <- beta # puts in the causal effect of price on
#demand.
names(gamma)[2] <- "price"

# ---- Demand for Apple Cinnamon Cheerios
W <- as.matrix(W)
Ts <- length(unique(x$store))
Tw <- length(unique(x$WEEK))
J <- length(unique(x$UPC))
exp_delta <- matrix(NA,Ts*Tw,J)
t <- 1
for (ts in 1:Ts) {
  store <- unique(x$store)[ts]
  for (tw in 1:Tw) {
    week <- unique(x$WEEK)[tw]
    W_temp <- W[x$WEEK==week & x$store==store,]
    exp_delta[t,] <- exp(cbind(1,W_temp)%*%gamma)
    t <- t + 1
    #print(t)
  }
}
share_est <- exp_delta/(1 + rowSums(exp_delta, na.rm = TRUE))
summary(colMeans(share_est, na.rm = TRUE))

# ---- Demand for Apple Cinnamon Cheerios
upc_acc <- "1600062760" 
# Apple cinnamon cheerios "family size"
share_acc <- 
  mean(x[x$UPC=="1600062760",]$share, na.rm = TRUE)
# this is calculated to determine the relative prices.
K <- 20
min_k <- -6
max_k <- -2
# range of relative prices
diff_k <- (max_k - min_k)/K
acc_demand <- matrix(NA,K,2)
min_t <- min_k
for (k in 1:K) {
  pr <- min_t + diff_k
  exp_delta2 <- exp_delta
  exp_delta2[x$UPC==upc_acc] <- 
    exp(as.matrix(cbind(1,pr,W[x$UPC==upc_acc,-1]))%*%gamma)
  ave_share <- matrix(NA,length(unique(x$UPC)),2)
  for (i in 1:length(unique(x$UPC))) {
    upc <- sort(unique(x$UPC))[i]
    ave_share[i,1] <- upc
    ave_share[i,2] <- 
      mean(exp_delta2[x$UPC==upc],na.rm = TRUE)
    #print(i)
  }
  ave_share[,2] <- 
    ave_share[,2]/(1 + sum(ave_share[,2], na.rm = TRUE))
  acc_demand[k,1] <- pr
  acc_demand[k,2] <- ave_share[ave_share[,1]==upc_acc,2]
  min_t <- min_t + diff_k
  #print("k")
  #print(k)
}

# ---- Value of Apple Cinnamon Cheerios
(0.5*(-3-acc_demand[5,1])*acc_demand[5,2]*267888011*(52/367))

# ---- Equilibrium Strategies in R
# a function for determining the equalibrium strategies.
q_fun <- function(theta,Ep) {
  Ep_run <- Ep[,1]
  Ep_pass <- Ep[,2]
  Ep_fail <- Ep[,3]
  V_rr <- - (1 - theta[1])*Ep_fail + theta[1]*Ep_run 
  V_rp <- - (1 - theta[2])*Ep_fail + theta[2]*Ep_run 
  V_pr <- - (1 - theta[3])*Ep_fail + theta[3]*Ep_pass 
  V_pp <- - (1 - theta[4])*Ep_fail + theta[4]*Ep_pass 
  qo <- (V_rp - V_rr)/((V_rp - V_rr) + (V_pr - V_pp))
  qd <- (V_pr - V_rr)/((V_pr - V_rr) + (V_rp - V_pp))
  for (i in 1:length(qo)) { qo[i] <- min(max(qo[i],0),1) } 
  for (i in 1:length(qd)) { qd[i] <- min(max(qd[i],0),1) }
  # forcing results to be probabilities.
  return(list(qo=qo,qd=qd))
}

# ---- Simulation of Third and Fourth Down Game
set.seed(123456789)
N <- 2000 # number of plays
theta <- c(0.2, 0.8, 0.5, 0.1)
# parameters of the model
# conditional probabilities
Y <- 50 + 20*runif(N)
# current yards to go.
Yk <- Y - rnorm(N,mean=35)
Yk <- ifelse(Yk > 0, Yk, 20)
# yards to go after punt.
Yp <- Y - rnorm(N,mean=15)
Yp <- ifelse(Yp > 0, Yp,0)
# yards to go after pass
Yr <- Y - rnorm(N,mean=3)
Yr <- ifelse(Yr > 0, Yr,0)
# yards to go after run
EP <- function(x) 5 - 5*x/100
# an expected points function to approximate figure above.
# equalibrium strategies
q3 = q_fun(theta, cbind(EP(Yr), EP(Yp), EP(100 - Yk)))
q4 = q_fun(theta, cbind(EP(Yr), EP(Yp), EP(100 - Y)))

# ---- Simulation of Third and Fourth Down Game
Pass <- runif(N) < q3$qo
success3 <- 
  runif(N) < Pass*(theta[3]*(1 - q3$qd) + theta[4]*q3$qd) +
  (!Pass)*(theta[1]*(1 - q3$qd) + theta[2]*q3$qd)
play = ifelse(Pass,"pass","run")  
# this is created to simulate the estimator below.
# fourth down
Pass <- runif(N) < q4$qo
success4 <- 
  runif(N) < Pass*(theta[3]*(1 - q4$qd) + theta[4]*q4$qd) +
  (!Pass)*(theta[1]*(1 - q4$qd) + theta[2]*q4$qd)

# ---- Simulation of Third and Fourth Down Game
mean(success3)

# ---- Simulation of Third and Fourth Down Game
mean(success4)

# ---- Simulated Moments OLS
set.seed(123456789)  
N <- 500   
a <- 2 
b <- 3 
x <- runif(N)  
u <- rnorm(N, mean=0, sd=2) 
y <- a + b*x + u  

f_1mom <- function(beta, y, X) {
  y <- as.matrix(y)
  X <- as.matrix(cbind(1,X))
  sos <- mean((y - X%*%beta)^2)
  return(sos)
}

f_2mom <- function(par, y, X) {
  y <- as.matrix(y)
  X <- as.matrix(cbind(1,X))
  sigma <- exp(par[1])  # use to keep positive
  beta <- par[-1]
  sos <- mean(((y - X%*%beta)^2 - sigma^2))^2
  return(sos)
}

a <- optim(par=c(2,3), fn = f_1mom, y=y, X=x)
# beta
a$par

# ---- Simulated Moments OLS
b <- optim(par=c(log(2),2,3), fn = f_2mom, y=y, X=x)
# sigma
exp(b$par[1])

# ---- Simulated Moments OLS
# beta
b$par[-1]

# ---- Simulated Moments OLS
f_gmm_simple <- function(par, y, X) {
  y <- as.matrix(y)
  X <- as.matrix(cbind(1,X))
  sigma <- exp(par[1])
  beta <- par[-1]
  sos <-  mean((y - X%*%beta)^2) + 
                 mean(((y - X%*%beta)^2 - sigma^2)^2) 
  return(sos)
}
c <- optim(par=c(log(2),2,3), fn = f_gmm_simple, y=y, X=x)
# sigma
exp(c$par[1])

# ---- Simulated Moments OLS
# beta
c$par[-1]

# ---- GMM OLS Estimator in R
f_gmm <- function(G, K) {
  G <- as.matrix(G)
  N <- dim(G)[2]
  if (K==dim(G)[1]) {
    # a check that the matrix G has K rows
    g <- rowMeans(G, na.rm = TRUE)
    W <- try(solve(G%*%t(G)/N), silent = TRUE)
    # try() lets the function work even if there is an error
    if (is.matrix(W)) {
      # if there is no error, W is a matrix.
      return(t(g)%*%W%*%g)
    }
    else {
      # allow estimation assuming W is identity matrix
      return(t(g)%*%g)
    }
  }
  else {
    return("ERROR: incorrect dimension")
  }
}

f_ols_gmm <- function(par, y, X) {
  y <- as.matrix(y)
  X <- as.matrix(cbind(1,X))
  sigma <- exp(par[1])
  beta <- par[2:length(par)]
  g1 <- y - X%*%beta
  g2 <- (y - X%*%beta)^2 - sigma^2
  return(f_gmm(t(cbind(g1,g2)),K=2))
}
d <- optim(par=c(log(2),2,3), fn = f_ols_gmm, y=y, X=x)
exp(d$par[1])

# ---- GMM OLS Estimator in R
d$par[2:3]

# ---- GMM of Returns to Schooling
y <- x1$lwage76
X <- cbind(x1$ed76, x1$exp, x1$exp2, x1$black, x1$reg76r,
           x1$smsa76r, x1$smsa66r, x1$reg662, x1$reg663,
           x1$reg664, x1$reg665,x1$reg666, x1$reg667,
           x1$reg668, x1$reg669)
x1$age2 <- x1$age76^2

# ---- GMM of Returns to Schooling
f_iv_gmm <- function(beta, y, X, Z) {
  y <- as.matrix(y)
  X <- as.matrix(cbind(1,X))
  Z <- as.matrix(Z) # matrix of instruments of schooling
  g1 <- Z[,1]*(y - X%*%beta)
  g2 <- Z[,2]*(y - X%*%beta)
  return(f_gmm(t(cbind(g1,g2)),K=2))
}

# ---- GMM of Returns to Schooling
X1 <- cbind(1,X)
beta <- solve(t(X1)%*%X1)%*%t(X1)%*%y
beta[2]

# ---- GMM of Returns to Schooling
a <- optim(par=beta, fn = f_iv_gmm, y=y, X=X, 
           Z=cbind(x1$nearc4,x1$momdad14))
a$par[2]

# ---- Third Down GMM Estimator in R
# the GMM estimator, which calls the general GMM function above.
p3_fun <- function(par,Ep,s,play) {
  theta <- exp(par)/(1 + exp(par))
  # using sigmoid function to keep values between 0 and 1
  q3 <- q_fun(theta,Ep)
  # determine the equalibrium strategies.
  # moments
  Pass <- play=="pass"
  g1 <- Pass*(s - theta[3]*(1 - q3$qd) - theta[4]*q3$qd)
  g2 <- (!Pass)*(s - theta[1]*(1 - q3$qd) - theta[2]*q3$qd)
  g3 <- Pass - q3$qo
  G <- t(cbind(g1,g2,g3))
  # note the transpose.
  return(f_gmm(G,3))
}

# ---- Third Down GMM Estimator in R
EP1 <- cbind(EP(Yr), EP(Yp), EP(100 - Yk))
a1 <- optim(par=log(2*theta),fn=p3_fun,Ep=EP1,
            s=success3,play=play,control = list(maxit=10000))
exp(a1$par)/(1 + exp(a1$par))

# ---- NFL Data
x <- read.csv("NFLQ1.csv", as.is = TRUE)
x$id <- as.numeric(row.names(x))
x$res_pos <- c(x$posteam[2:dim(x)[1]],NA)
x$res_ep <- c(x$ep[2:dim(x)[1]],NA)
x$res_ep <- ifelse(x$posteam==x$res_pos,x$res_ep,-x$res_ep)
x$res_game <- c(x$game_id[2:dim(x)[1]],NA)
x$res_down <- c(x$down[2:dim(x)[1]],NA)
x$diff_ep <- x$res_ep - x$ep
x$diff_ep <- ifelse(x$game_id==x$res_game,x$diff_ep,NA)
x$year <- sub("-.*","",x$game_date)
# this uses "real expressions."
# it subs out everything after the "-".
x$succ <- NA
x$succ <- ifelse(x$res_down==1 & x$posteam==x$res_pos & 
                   x$down==3,1,x$succ)
x$succ <- ifelse(x$res_down==4,0,x$succ)
x$pct_field <- x$yardline_100/100
x$year <- as.numeric(x$year)

# ---- Estimating Third Down Game in R
lm_run <- lm(diff_ep ~ ydstogo + pct_field + year, 
             data=x[x$play_type=="run" & 
                      x$down==3 & x$succ==1,])
lm_pass <- lm(diff_ep ~ ydstogo + pct_field + year, 
                data=x[x$play_type=="pass" & 
                         x$down==3 & x$succ==1,])
lm_punt <- lm(diff_ep ~ ydstogo + pct_field + year, 
          data=x[x$play_type=="punt",])

# ---- Estimating Third Down Game in R
X <- as.matrix(cbind(1,x$ydstogo,x$pct_field,x$year))
x$pass_ep <- x$ep + X%*%lm_pass$coefficients
x$run_ep <- x$ep + X%*%lm_run$coefficients
x$punt_ep <- x$ep + X%*%lm_punt$coefficients

# ---- Estimating Third Down Game in R
theta_hat <- matrix(NA,4*30,4)
k <- 1
for (i in 1:4) {
  tg <- i # to go distance.
  for (j in 1:30) {
    yl <- 29 + j # yardline
    # create subset for analysis
    index <- x$down==3 & 
      x$yardline_100 > yl & x$yardline_100 < (yl+20) &
      x$ydstogo > tg - 2 & x$ydstogo < tg + 2 & 
      (x$play_type=="pass" | x$play_type=="run")
    y <- x[index,]
    index_na <- 
      is.na(rowSums(cbind(y$run_ep,y$pass_ep,y$punt_ep,
                          y$succ, 
                          (y$play_type=="pass" | 
                             y$play_type=="run"))))==0
    # GMM to determine parameters (conditional probabilities)
    y_na <- y[index_na,]
    a1 <- optim(par=rnorm(4,mean=0,sd=2),fn=p3_fun,
                Ep=cbind(y_na$run_ep,y_na$pass_ep,
                         y_na$punt_ep),
            s=y_na$succ,play=y_na$play_type,
            control = list(maxit=10000))
    theta_hat[k,] <- exp(a1$par)/(1 + exp(a1$par))
    k <- k + 1
    #print(k)
  }
}

# ---- Predicting the Fourth Down Game
lm_over <- lm(ep ~ pct_field + I(pct_field^2), 
              data=x[x$down==1,])
x$over_ep <- -cbind(1,(1-x$pct_field),
                    (1-x$pct_field)^2)%*%lm_over$coefficients

# ---- Predicting the Fourth Down Game
p4_fun <- function(theta,Ep) {
  q4 <- q_fun(theta,Ep)
  p4p <- q4$qo*(theta[3]*(1 - q4$qd) + theta[4]*q4$qd)
  p4r <- (1 - q4$qo)*(theta[1]*(1 - q4$qd) + theta[2]*q4$qd)
  p4 <- p4r + p4p
  Epgfi <- p4r*Ep[,1] + p4p*Ep[,2] + (1 - p4)*Ep[,3]
  # expected points going for it.
  return(list(p4=p4,Epgfi=Epgfi))
}

# ---- Predicting the Fourth Down Game
tab_res <- prob_actual <- prob_pred <- matrix(NA,4,30)
k <- 1
for (i in 1:4) {
  tg <- i # to go distance.
  for (j in 1:30) {
    yl <- 29 + j # yardline
    # create subset for analysis
    index3 <- x$down==3 & 
      x$yardline_100 > yl & x$yardline_100 < (yl+20) &
      x$ydstogo > tg - 2 & x$ydstogo < tg + 2 & 
      (x$play_type=="pass" | x$play_type=="run")
    y <- x[index3,]
    # determine predicted success on 4th down.
    succ4 <- p4_fun(theta_hat[k,], 
                    cbind(y$run_ep,y$pass_ep,y$over_ep))
    # Actual frequency of going for it on 4th down.
    index4 <- x$down==4 & 
      x$yardline_100 > yl & x$yardline_100 < (yl+20) & 
      x$ydstogo > tg - 2 & x$ydstogo < tg + 2
    z <- x[index4,]
    z$go <- ifelse(z$play_type=="run" | 
                     z$play_type=="pass",1,NA)
    z$go <- ifelse(z$play_type=="punt",0,z$go)
    # relative value of punting
    tab_res[i,j] <- mean(y$punt_ep - succ4$Epgfi, 
                         na.rm = TRUE)
    # predicted probability of going for it
    prob_pred[i,j] <- mean(y$punt_ep - succ4$Epgfi < 0, 
                           na.rm = TRUE)
    # actual probability of going for it.
    prob_actual[i,j] <- mean(z$go,na.rm = TRUE)
    k <- k + 1
    #print(k)
  }
}

# ---- Sealed Bid Simulation
set.seed(123456789)
M <- 1000  # number of simulated auctions.
data1 <- matrix(NA,M,12)
for (i in 1:M) {
  N <- round(runif(1, min=2,max=10)) # number of bidders.
  v <- runif(N) # valuations, uniform distribution.
  b <- (N - 1)*v/N # bid function
  p <- max(b)  # auction price
  x <- rep(NA,10)
  x[1:N] <- b  # bid data
  data1[i,1] <- N
  data1[i,2] <- p
  data1[i,3:12] <- x
}
colnames(data1) <- c("Num","Price","Bid1",
                     "Bid2","Bid3","Bid4",
                     "Bid5","Bid6","Bid7",
                     "Bid8","Bid9","Bid10")
data1 <- as.data.frame(data1)

# ---- Sealed Bid Estimator in R
sealed_2bid <- function(bids, eps=0.5) {
  # eps for "small" number for finite difference method 
  # of taking numerical derivatives.
  values <- rep(NA,length(bids))
  for (i in 1:length(bids)) {
    H_hat <- mean(bids < bids[i])
    # bid probability distribution
    h_hat <- (mean(bids < bids[i] + eps) - 
      mean(bids < bids[i] - eps))/(2*eps)
    # bid density
    values[i] <- bids[i] + H_hat/h_hat
  }
  return(values)
}


bids <- data1[data1$Num==2,3:4]
bids <- as.vector(as.matrix(bids)) # all the bids
values <- sealed_2bid(bids)

# ---- English Auction Estimator in R
english_2bid <- function(price, K=100, eps=1e-8) {
  # K number of finite values.
  # eps small number for getting the probabilities 
  # calculated correctly.
  min1 <- min(price)
  max1 <- max(price)
  diff1 <- (max1 - min1)/K
  Fv <- matrix(NA,K,2)
  min_temp <- min1 - eps
  max_temp <- min_temp + diff1
  # determines the boundaries of the cell.
  Fv[1,1] <- (min_temp + max_temp)/2
  gp <- mean(price > min_temp & price < max_temp)
  # price probability
  Fv[1,2] <- gp/2  # initial probability
  for (k in 2:K) {
    min_temp <- max_temp - eps
    max_temp <- min_temp + diff1
    Fv[k,1] <- (min_temp + max_temp)/2
    gp <- mean(price > min_temp & price < max_temp)
    Fv[k,2] <- gp/(2*(1 - Fv[k-1,2])) + Fv[k-1,2]
    # cumulative probability
  }
  return(Fv)
}

# ---- English Auction Estimator in R
M <- 10000
data2 <- matrix(NA,M,2)
for (i in 1:M) {
  N <- round(runif(1, min=2,max=10))
  v <- rnorm(N) # normally distributed values
  b <- v  # bid
  p <- -sort(-b)[2]  # auction price
  data2[i,1] <- N
  data2[i,2] <- p
}
colnames(data2) <- c("Num","Price")
data2 <- as.data.frame(data2)

# ---- English Auction Estimator in R
price <- data2$Price[data2$Num==2] 
# restrics the data to auctions w/ 2 bidders.
Fv <- english_2bid(price)

# ---- Timber Data
x <- read.csv("auctions.csv", as.is = TRUE)
lm1 <- lm(log_amount ~ as.factor(Salvage) + Acres + 
            Sale.Size + log_value + Haul + 
            Road.Construction + as.factor(Species) + 
            as.factor(Region) + as.factor(Forest) + 
            as.factor(District), data=x)
# as.factor creates a dummy variable for each entry under the 
# variable name.  For example, it will have a dummy for each 
# species in the data.
x$norm_bid <- NA
x$norm_bid[-lm1$na.action] <- lm1$residuals
# lm object includes "residuals" term which is the difference
# between the model estimate and the observed outcome.
# na.action accounts for the fact that lm drops 
# missing variables (NAs)

# ---- Sealed Bid Auctions
y <- x[x$num_bidders==2 & x$Method.of.Sale=="S",]
bids <- y$norm_bid
values <- sealed_2bid(bids)
summary(bids)

# ---- Sealed Bid Auctions
summary(values)

# ---- English Auctions
y <- x[x$num_bidders==2 & x$Method.of.Sale=="A",]
price <- y[y$Rank==2,]$norm_bid
Fv <- english_2bid(price)

# ---- Large English Auction Estimator in R
english_Nbid <- function(price, N, K=100, eps=1e-8) {
  min1 <- min(price)
  max1 <- max(price)
  diff1 <- (max1 - min1)/K
  Fv <- matrix(NA,K,2)
  min_temp <- min1 - eps
  max_temp <- min_temp + diff1
  Fv[1,1] <- (min_temp + max_temp)/2
  gp <- mean(price > min_temp & price < max_temp)
  Fv[1,2] <- (gp/N)^(1/(N-1))
  for (k in 2:K) {
    min_temp <- max_temp - eps
    max_temp <- min_temp + diff1
    Fv[k,1] <- (min_temp + max_temp)/2
    gp <- mean(price > min_temp & price < max_temp)
    Fv[k,2] <- 
      gp/(N*(N-1)*(Fv[k-1,2]^(N-2))*(1 - Fv[k-1,2])) + 
      Fv[k-1,2]
  }
  return(Fv)
}
y2 <- x[x$num_bidders > 5 & x$Method.of.Sale=="A",]
# English auctions with at least 6 bidders.
price2 <- y2$norm_bid[y2$Rank==2]
Fv6 <- english_Nbid(price2, N=6)
Fv3 <- english_Nbid(price2, N=3)
Fv2 <- english_2bid(price2)

# ---- Large Sealed Bid Auction Estimator in R
sealed_Nbid <- function(bids,N, eps=0.5) {
  values <- rep(NA,length(bids))
  for (i in 1:length(bids)) {
    H_hat <- mean(bids < bids[i])
    h_hat <- (mean(bids < bids[i] + eps) - 
      mean(bids < bids[i] - eps))/(2*eps)
    G_hat <- H_hat^(N-1)
    g_hat <- (N-1)*h_hat*H_hat^(N-2)
    values[i] <- bids[i] + G_hat/g_hat
  }
  return(values)
}

y_6 <- x[x$num_bidders > 5 & x$Method.of.Sale=="S",]
bids_6 <- y_6$norm_bid
values_6 <- sealed_Nbid(bids_6, N=6,eps=3)

# ---- Simulated Panel Data
set.seed(123456789)
N <- 1000  # 1000 individuals
T <- 2    # 2 time periods
a <- -2
b <- 3
d <- -4
u <- c(5,6)  # unobserved characteristic in the two periods.
x1 <- runif(N)
x2 <- x1 + runif(N)  # change in X over time.
x <- as.matrix(rbind(x1,x2))  # creates a matrix T x N.
e <- matrix(rnorm(N*T),nrow = T)  
# additional unobserved characteristic
y <- a + b*x + d*u + e
# matrix with T rows and N columns.

# ---- OLS Estimation of First Differences
diffy <- y[2,] - y[1,]
diffx <- x[2,] - x[1,]
lm1 <- lm(diffy ~ diffx)

# ---- Difference in Difference Estimator in R
f_did <- function(Y,treat) {
  y1 <- Y[1,]
  y2 <- Y[2,]
  did <- matrix(NA,3,3)  
  # creates the difference in difference matrix
  did[1,1] <- mean(y2[treat==1]) 
  # calculates the average outcomes for each
  did[2,1] <- mean(y1[treat==1])
  did[1,2] <- mean(y2[treat==0])
  did[2,2] <- mean(y1[treat==0])
  did[3,1] <- did[1,1] - did[2,1]  
  # calculates the differences.
  did[3,2] <- did[1,2] - did[2,2]
  did[1,3] <- did[1,1] - did[1,2]
  did[2,3] <- did[2,1] - did[2,2]
  did[3,3] <- did[3,1] - did[3,2]
  row.names(did) <- c("Period 2", "Period 1", "Diff")
  colnames(did) <- c("Treated", "Not Treated", "Diff")
  return(did)
}

# ---- Difference in Difference Estimator in R
set.seed(123456789)
treat <- runif(N) < 0.5
x2 <- x1 + treat  
# this time the change is 1 for the treated group.
x <- rbind(x1,x2)
y <- a + b*x + d*u + e
did1 <- f_did(y,treat)

# ---- Data from Card and Krueger (1994)
x <- read.csv("cardkrueger.csv", as.is = TRUE)
x1 <- cbind(x$SHEET,x$EMPFT,x$EMPPT,x$STATE,1)
# SHEET is the firm ID.
# this includes the initial employment levels.
# column of 1s added to represent the initial time period.
colnames(x1) <- c("SHEET","FT","PT","STATE","TIME")
# FT - fulltime, PT - parttime.
x1 <- as.data.frame(x1)
x1$SHEET <- as.numeric(as.character(x1$SHEET))
x1[x1$SHEET==407,]$SHEET <- c(4071,4072)
# there is an issue with the labeling in the data.
# two firms with the same label.
x2 <- cbind(x$SHEET,x$EMPFT2,x$EMPPT2,x$STATE,2)
# the second period of data.
colnames(x2) <- c("SHEET","FT","PT","STATE","TIME")
x2 <- as.data.frame(x2)
x2$SHEET <- as.numeric(as.character(x2$SHEET))
# a number of variables are changed into "factors"
# as.numeric(as.character()) changes them back into numbers.
x2[x2$SHEET==407,]$SHEET <- c(4071,4072)
x3 <- rbind(x1,x2)  # putting both periods together.
colnames(x3) <- c("SHEET","FT","PT","STATE","TIME")
x3$FT <- as.numeric(as.character(x3$FT))

# ---- Data from Card and Krueger (1994)
x3$PT <- as.numeric(as.character(x3$PT))

# ---- Difference in Difference Estimates
Y <- rbind(x3$FT[x3$TIME==1] + x3$PT[x3$TIME==1],
           x3$FT[x3$TIME==2] + x3$PT[x3$TIME==2])
index_na <- is.na(colSums(Y))==0
Y1 <- Y[,index_na]
treat <- x3$STATE[x3$TIME==1]==1
treat1 <- treat[index_na]
did2 <- f_did(Y1,treat1)

# ---- Fixed Effects Estimator in R
f_fe <- function(Y, X=NULL, cross=TRUE) {
  Y <- as.matrix(Y)
  T <- dim(Y)[1]
  N <- dim(Y)[2]
  XT <- matrix(rep(c(1:T),N), nrow=T)
  # creates a T x N matrix with numbers 1 to T in each row
  y <- as.vector(Y)
  t <- as.vector(XT)
  # set up for different cases
  if (cross) { # create cross-section dummies
    XC <- t(matrix(rep(c(1:N),T), nrow=N))
    # creates a T x N matrix with 1 to N in each column
    c <- as.vector(XC)
  }
  if (is.null(X)==0) { # create treatment variable
    X <- as.matrix(X)
    treat <- as.vector(X)
  }
  # estimator
  if (cross & is.null(X)==0) { # standard case
    lm1 <- lm(y ~ treat + as.factor(t) + as.factor(c))
  } 
  else {
    if (is.null(X)==0) { # no cross-section
      lm1 <- lm(y ~ treat + as.factor(t))
    } 
    else { # no treatment
      lm1 <- lm(y ~ as.factor(t))
    }
  }
  return(lm1)
}

# ---- Fixed Effects Estimator in R
set.seed(123456789)
N <- 100
T <- 10
alpha <- runif(N)
gamma <- runif(T)
beta <- 3
epsilon <- matrix(rnorm(N*T),nrow=T)
treat <- runif(N) < 0.5
y <- t(matrix(rep(alpha,T),nrow = N)) + gamma + epsilon
y[1,] <- y[1,] + beta*treat
treat1 <- matrix(0,T,N)
treat1[1,] <- treat

# ---- Fixed Effects Estimator in R
# standard estimator
lm1 <- f_fe(y, treat1)
# No individual fixed effects estimator
lm2 <- f_fe(y, treat1, cross = FALSE)
# Adjusted estimator
y0 <- y[2:T,]  # pre-treatment outcomes.
alphahat <- colMeans(y0) # calculate alpha.
y2 <- y - t(matrix(rep(alphahat,T),nrow=N))  
# adjust outcome.
lm3 <- f_fe(y2, treat1, cross = FALSE)
# Two step estimator
lm4 <- f_fe(y0, cross = FALSE)  # adjust for time effects.
y0_res <- matrix(lm4$residuals, nrow=T-1)
alpha_hat <- colMeans(y0_res) # calculate alpha.
y3 <- y - t(matrix(rep(alpha_hat,T),nrow=N)) # adjust outcome
lm5 <- f_fe(y3, treat1, cross=FALSE)

# ---- NLSY97
x <- read.csv("NLSY97Panel.csv",as.is=TRUE)
x_names <- read.csv("NLSY97Panel_names.csv",
                    header=FALSE,as.is = TRUE)
colnames(x) <- as.vector(x_names[,1])
# create two matrices, with 18 (years) 
# rows 8984 (individuals) columns
# one for income and one for hours worked.
year <- c(1997:2014)
year1 <- c("97","98","99","00","01","02","03",
           "04","05","06","07","08",
           "09","10","11","12","13","14")
# below we need both versions of year.
W <- Y <- matrix(NA,18,8984)
for (i in 1:18) {
  hrs_name <- paste("CVC_HOURS_WK_YR_ALL_",
                    year1[i],"_XRND",sep="")
  # paste() is used to concatenate strings.
  inc_name <- paste("YINC_1700_",year[i],sep="")
  if (hrs_name %in% colnames(x)) {
    Y[i,] <- ifelse(x[,colnames(x)==hrs_name] >= 0,
                    x[,colnames(x)==hrs_name],NA)
  }
  # %in% asks whether something is an element of a set.
  if (inc_name %in% colnames(x)) {
    W[i,] <- ifelse(x[,colnames(x)==inc_name] >= 0,
                    x[,colnames(x)==inc_name],NA)
  }
}
rate_07 <- W[11,]/Y[11,]  
# calculates the wage rate for each person.
x$treat <- ifelse(rate_07<7.26 | W[11,]==0 | Y[11,]==0,1,0)
# treated if earn less than 7.26/hour or no earnings in 2007.

# ---- Fixed Effects Estimators of the Minimum Wage
N <- 600 # reduce the size for computational reasons.
T <- 18
y1 <- Y[,1:N]
treat1 <- matrix(0,T,N)
for (i in 11:T) {
  treat1[i,] <- x$treat[1:N]
}
lm1 <- f_fe(y1, treat1)

# ---- Fixed Effects Estimators of the Minimum Wage
N <- 8984  # full data set
y0 <- Y[1:10,1:N]  # pre-treatment
alpha_hat <- colMeans(y0, na.rm = TRUE)
y1 <- Y - t(matrix(rep(alpha_hat,T), nrow = N))
treat1 <- matrix(0,T,N)
for (i in 11:T) {
  treat1[i,] <- x$treat[1:N]
}
lm2 <- f_fe(y1, treat1, cross=FALSE)

# ---- Fixed Effects Estimators of the Minimum Wage
lm3 <- f_fe(y0, cross=FALSE)
y0_res <- y0 - matrix(rep(lm3$coefficients,N),nrow=10)
alpha_hat <- colMeans(y0_res, na.rm = TRUE) # calculate alpha.
y3 <- Y - t(matrix(rep(alpha_hat,T),nrow=N)) # adjust outcome
lm4 <- f_fe(y3, treat1, cross=FALSE)

# ---- Are Workers Better Off?
a <- mean(x[x$treat==1,]$YINC_1700_2007, na.rm = TRUE)
b <- mean(x[x$treat==1,]$CVC_HOURS_WK_YR_ALL_07_XRND, 
          na.rm = TRUE)
c <- a/b  # 2007 wage rate
d <- mean(x[x$treat==1,]$YINC_1700_2010, na.rm = TRUE)  
# 2010 income
e <- mean(x[x$treat==1,]$CVC_HOURS_WK_YR_ALL_10_XRND, 
          na.rm = TRUE)  
# 2010 hours
d - c*(e + 270)

# ---- Are Workers Better Off?
# actual less counter-factual

# ---- Synthetic Synthetic Control Data
set.seed(123456789)
N <- 200  # individuals
T <- 35  # time periods
K <- 3 # factors
sig <- 0.1  # noise
F <- matrix(3*runif(T*K), nrow=T) # factors
Lambda <- matrix(exp(rnorm(N*K)), nrow=K) 
# weights are positive
Lambda <- t(t(Lambda)/rowSums(t(Lambda)))  
# sum weights to 1
E <- matrix(rnorm(T*N,mean=0,sd=sig),nrow=T) # unobserved
Ybar <- F%*%Lambda  # average outcome
Ys <- Ybar + E  # actual outcome

# ---- OLS Weights in R
lm1 <- lm(Ys[1:30,1] ~ Ys[1:30,2:5])
omega_hat <- lm1$coefficients
y1_hat_ols <- cbind(1,Ys[31:35,2:5])%*%omega_hat

# ---- A “Wide” Data Problem
tab_res <- matrix(NA,28,2)
for (i in 2:29) {
  lm1 <- lm(Ys[1:30,1] ~ Ys[1:30,2:i])
  omega_hat <- lm1$coefficients
  res <- Ys[31:35,1] - cbind(1,Ys[31:35,2:i])%*%omega_hat
  tab_res[i-1,1] <- i
  tab_res[i-1,2] <- mean(res^2)^(0.5)
}
# creates a table of the rmse for different numbers of 
# explanatory variables.

# ---- A “Wide” Data Problem
y1 <- Ys[1:30,1]
Y_n1 <- Ys[1:30,-1]
#omega_hat <- solve(t(Y_n1)%*%Y_n1)%*%t(Y_n1)%*%y1

# ---- Synthetic Control Estimator in R
f_sc <- function(par,yt,ynt) {
  yt <- as.matrix(yt)
  ynt <- as.matrix(ynt)
  omega <- exp(par)/(sum(exp(par)))  
  # the restriction on the weights.
  sos <- mean((yt - ynt%*%omega)^2)
  # sum of squares
  return(sos)
}
J <- dim(Y_n1)[2]
a <- optim(par=rnorm(J), fn=f_sc, yt=y1, ynt=Y_n1,
              control = list(trace=0,maxit=1000000))
omega_hat <- exp(a$par)/sum(exp(a$par))
y1_hat_sc <- Ys[31:35,-1]%*%omega_hat

# ---- LASSO in R
f_reg <-function(omega,y_t,Y_nt,th1 = 0) {
  y_t <- as.matrix(y_t)
  Y_nt <- as.matrix(Y_nt)
  sos <- (y_t - cbind(1,Y_nt)%*%omega)^2 + th1*sum(abs(omega))
  return(mean(sos, na.rm = TRUE))
}

# ---- LASSO in R
y1_r <- y1[1:25]  # training data
y1_t <- y1[26:30]  # test data
Y_n1_r <- Y_n1[1:25,]
Y_n1_t <- Y_n1[26:30,]

# ---- LASSO in R
f_lasso <- function(y_tr,y_tt,Y_ntr,Y_ntt,K=3) {
  y_tr <- as.matrix(y_tr)
  y_tt <- as.matrix(y_tt)
  Y_ntr <- as.matrix(Y_ntr)
  Y_ntt <- as.matrix(Y_ntt)
  set.seed(123456789)
  theta_values <- c(1:K)-1
  J <- dim(Y_ntr)[2]
  omega_th <- NULL
  rmse_old <- 10000  # some large number.
  for (k in 1:K) {
    ai <- optim(par=rep(0,J+1), fn=f_reg, y_t=y_tr, 
                Y_nt=Y_ntr, th1 = theta_values[k],
                control = list(maxit=10000))
    omega <- ai$par
    rmse_new <- mean((y_tt - cbind(1,Y_ntt)%*%omega)^2)^(0.5)
    if (rmse_new < rmse_old) {
      omega_th <- omega
      rmse_old <- rmse_new
      #print(rmse_new)
    }
  }
  return(omega_th)
}

omega_hat <- f_lasso(y1_r,y1_t,Y_n1_r,Y_n1_t)
y1_hat_lasso <- cbind(1,Ys[31:35,-1])%*%omega_hat

# ---- Convex Factor Model Estimator in R
f_cmf <- function(par,Y,K,Reps=10) {
  eps <- 1e-20
  set.seed(123456789)
  Y <- as.matrix(Y)
  T <- dim(Y)[1]
  N <- dim(Y)[2]
  sig <- exp(par[1])
  F <- matrix(exp(par[2:(K*T+1)]),nrow=T)
  p <- matrix(0,T,N) 
  for (r in 1:Reps) {
    L <- matrix(runif(N*K),nrow=K)
    L <- as.matrix(t(t(L)/rowSums(t(L))))
    p <- p + dnorm((Y - F%*%L)/sig)
  }
  p <- p/Reps
  # small number added becuase of logging in the next step.
  log_lik <- -(mean(log(p+eps)) - log(sig))
  return(log_lik)
}

# ---- Convex Factor Model Estimator in R
part <- c(log(.1),rnorm(15,mean=0,sd=1))
a1 <- optim(par=part,fn=f_cmf,Y=Ys[1:5,],K=3,
            control = list(trace = 0,maxit=1000000))
sighat <- exp(a1$par[1])
sighat

# ---- Convex Factor Model Estimator in R
Fhat <- matrix(exp(a1$par[2:length(a1$par)]), nrow=5)

# ---- Convex Factor Model Estimator in R
f_lambda <- function(par, Y, F, sig) {
  eps <- 1e-20
  Y <- as.matrix(Y)
  F <- as.matrix(F)
  L <- as.matrix(exp(par)/sum(exp(par)))
  log_lik <- -sum(log(dnorm((Y - F%*%L)/sig) + eps))
  return(log_lik) 
}

# ---- Convex Factor Model Estimator in R
Lhat <- matrix(NA,3,200)
for (i in 1:200) {
  parti <- rnorm(3,mean=0,sd=20)
  ai <- optim(par=parti, fn=f_lambda, Y=Ys[1:5,i], 
              F=Fhat, sig=sighat)
  Lhat[,i] <- exp(ai$par)/sum(exp(ai$par))
  #print(i)
}

# ---- Convex Factor Model Estimator in R
Ln1 <- Lhat[,2:200]
L1 <- Lhat[,1]
Yn1 <- Ys[31:35,2:200]
y1_hat_fm <- Yn1%*%t(Ln1)%*%solve(Ln1%*%t(Ln1))%*%L1

# ---- NLSY97 Data
# using the same data as Chapter 9
N2 <- 600  # restrict for computational reasons.
T2 <- 18
Y2 <- Y[,1:N2]
W2 <- W[,1:N2]
rate_07 <- W2[11,]/Y2[11,]  
# calculates the wage rate for each person.
treat1 <- ifelse(rate_07<7.26 | W2[11,]==0 | Y2[11,]==0,1,0)
treat <- matrix(0,T2,N2)
for (i in 11:T2) {
  treat[i,] <- treat1[1:N2]
}
lm1 <- f_fe(Y2, treat)
# fixed effects regression.

# ---- NLSY97 Data
Y2 <- matrix(NA,T2,N2)
Y2[-lm1$na.action] <- lm1$residuals
# na.action is an index of the NAs created in lm()
# remember we can index a matrix as if it is a vector.
Y_t <- Y2[,treat1==1]
Y_t <- Y2[,is.na(colSums(Y_t))==0]
Y_t <- Y_t[,1:5] # restrict for computational reasons.
Y_nt <- Y2[,treat1==0]
Y_nt <- Y_nt[,is.na(colSums(Y_nt))==0]
# split into treated and non-treated groups
# keep only those with data observed in all time-periods.

# ---- Synthetic Control Estimates of the Minimum Wage Effect
N_t <- dim(Y_t)[2]
N_nt <- dim(Y_nt)[2]
mat_treat <- matrix(NA,8,N_t)
for (i in 1:N_t) {
  pari <- rnorm(N_nt)
  ai <- optim(par=pari, fn=f_sc, yt=Y_t[1:10,i], 
              ynt=Y_nt[1:10,], 
              control = list(trace=0,maxit=100000000))
  omega <- exp(ai$par)/sum(exp(ai$par))
  mat_treat[,i] <- Y_t[11:18,i] - Y_nt[11:18,]%*%omega
  #print(i)
}
mat_treat <- mat_treat + lm1$coefficients[2]
# add back in the results of the fixed effects.
plot_res_sc <- matrix(NA,8,3)
for (i in 1:8) {
  plot_res_sc[i,] <- quantile(mat_treat[i,],c(0.2,0.5,0.8),
                              na.rm = TRUE)
}
# quantiles of results at 0.2, 0.5, and 0.8.

# ---- LASSO Estimates of the Minimum Wage Effect
Y_tr <- Y_t[1:8,]  # training data
Y_tt <- Y_t[9:10,]  # test data
Y_ntr <- Y_nt[1:8,]
Y_ntt <- Y_nt[9:10,]
treat3 <- matrix(NA,8,dim(Y_t)[2])
for (i in 1:dim(Y_t)[2]) {
  omega <- f_lasso(y_tr=Y_tr[,i],y_tt=Y_tt[,i],
                   Y_ntr=Y_ntr,Y_ntt=Y_ntt,K=10)
  treat3[,i] <- Y_t[11:18,i] - cbind(1,Y_nt[11:18,])%*%omega
  #print(i)
}

treat3 <- treat3 + lm1$coefficients[2]

plot_res_ls <-matrix(NA,8,3)
for (i in 1:8) { 
  plot_res_ls[i,] <- quantile(treat3[i,],c(0.2,0.5,0.8), 
                              na.rm = TRUE) 
}

# ---- Factor Model Estimates of the Minimum Wage Effect
Y_1t <- colMeans(Y[1:5,treat0==1], na.rm = TRUE)
Y_2t <- colMeans(Y[6:10,treat0==1], na.rm = TRUE)
Y_3t <- colMeans(Y[11:15,treat0==1], na.rm = TRUE)
Y_1nt <- colMeans(Y[1:5,treat0==0], na.rm = TRUE)
Y_2nt <- colMeans(Y[6:10,treat0==0], na.rm = TRUE)
Y_3nt <- colMeans(Y[11:15,treat0==0], na.rm = TRUE)
Y_t <- rbind(Y_1t,Y_2t,Y_3t)
index_t_na <- is.na(colMeans(Y_t))==0
Y_t <- Y_t[,index_t_na]
Y_nt <- rbind(Y_1nt,Y_2nt,Y_3nt)
Y_nt <- Y_nt[,is.na(colMeans(Y_nt))==0]
Y_fm <- cbind(Y_t,Y_nt)
N_t <- dim(Y_t)[2]
N_nt <- dim(Y_nt)[2]

# ---- Factor Model Estimates of the Minimum Wage Effect
part <- c(log(400),rnorm(6,mean=0,sd=10))
a <- optim(par=part, fn=f_cmf, 
           Y=Y_fm[1:2,], K=3, Reps=100, 
            control = list(trace = 0,maxit=1000000))
# sigma
sighat <- exp(a$par[1])
sighat

# ---- Factor Model Estimates of the Minimum Wage Effect
Fhat <- matrix(exp(a$par[2:length(a$par)]), nrow=2)

# ---- Factor Model Estimates of the Minimum Wage Effect
Lhat <- matrix(NA,3,dim(Y_fm)[2])
set.seed(123456789)
for (i in 1:dim(Y_fm)[2]) {
  ai <- optim(par=rnorm(3,mean=0,sd=1), fn=f_lambda, 
              Y=Y_fm[1:2,i], F=Fhat, sig=sighat)
  Lhat[,i] <- exp(ai$par)/sum(exp(ai$par))
  #print(i)
}

# ---- Factor Model Estimates of the Minimum Wage Effect
Lhat_t <- Lhat[,1:N_t]
Lhat_nt <- Lhat[,(N_t+1):dim(Lhat)[2]]
Omega <- t(Lhat_nt)%*%solve(Lhat_nt%*%t(Lhat_nt))%*%Lhat_t 
itt <- Y_t[3,] - Y_nt[3,]%*%Omega 
summary(as.vector(itt))

# ---- Factor Model Estimates of the Minimum Wage Effect
W_2t <- colMeans(W[6:10,treat0==1], na.rm = TRUE)
W_2t <- W_2t[index_t_na]
W_3t <- colMeans(W[11:15,treat0==1], na.rm = TRUE)
W_3t <- W_3t[index_t_na]
inc <- W_3t - (Y_3t[index_t_na] + itt)*W_2t/Y_2t[index_t_na]
summary(as.vector(inc[is.na(inc)==0 & is.infinite(inc)==0]))

# ---- Simulation of Two-Type Mixture
set.seed(123456789)
require(mvtnorm)
N <- 10000
mu <- c(0,10,-1,3)
Sig <- diag(1,4)*c(2,1,3,1) 
# diagonal matrix with different variances.
x <- rmvnorm(N,mean=mu,sigma=Sig)
alpha <- 0.4
ranN <- runif(N)
y1 <- ifelse(ranN < alpha,x[,1],x[,2])
y2 <- ifelse(ranN < alpha,x[,3],x[,4])

# ---- Knowing the Component Distributions
q_y2 <- quantile(y2,0.5)
a1 <- density(y2)$y[315]  # about the median
b1 <- dnorm(q_y2,mean=3)
c1 <- dnorm(q_y2,mean=-1,sd=3^(0.5))
(a1 - b1)/(c1 - b1)

# ---- Observing Multiple Signals
min1 <- min(y1,y2)
max1 <- max(y1,y2)
K1 <- 10
K2 <- 7
eps <- 1e-5
del1 <- (max1 - min1)/K1
del2 <- (max1 - min1)/K2
prob_mat <- matrix(NA,K2+1,K1+1)
# conditional probability matrix
prob_mat_x <- matrix(NA,K2+1,3)
# actual hidden type conditional probability matrix
low1 <- min1 - eps
high1 <- low1 + eps + del1
for (k1 in 1:K1) {
  low2 <- min1 - eps
  high2 <- low2 + eps + del2
  prob_mat[1,1+k1] <- (low1 + high1)/2
  y1_c <- y1[y2 > low1 & y2 < high1] # conditioning
  for (k2 in 1:K2) {
    prob_mat[1+k2,1] <- (low2 + high2)/2
    prob_mat[1+k2,1+k1] <- mean(y1_c > low2 & y1_c < high2)
    # probability conditional on 2nd signal
    prob_mat_x[1+k2,2] <- mean(x[,1] > low2 & x[,1] < high2)
    prob_mat_x[1+k2,3] <- mean(x[,2] > low2 & x[,2] < high2)
    # probabilities conditional on actual hidden type.
    low2 <- high2 - eps
    high2 <- low2 + eps + del2
    #print(k2)
  }
  low1 <- high1 - eps
  high1 <- low1 + eps + del1
  #print(k1)
}
prob_mat_x[,1] <- prob_mat[,1]

# ---- Simulation of Two Signal Data
set.seed(123456789)
N <- 10000
u <- c(1:4)
p <- c(0.2,0.5,.25,0.05)
ranN <- runif(N)
theta <- ifelse(ranN < p[1], u[1],
               ifelse(ranN < p[2], u[2],
                      ifelse(ranN < p[3], u[3], u[4])))
e1 <- rnorm(N,mean=0,sd=0.3)
e2 <- rnorm(N,mean=0,sd=0.3)
x1 <- 1 + .25*theta + e1
x2 <- 0.5 + 0.1*theta + e2
summary(x1)

# ---- Simulation of Two Signal Data
summary(x2)

# ---- Mixture Model Estimator in R
mixmod_fun <- function(X,centers=2,tol=1e-9,
                            maxiter=500,verb=FALSE) {
  X <- as.matrix(X)
  
  # find the initial set of types using kmeans().
  a1 <- kmeans(X,centers)
  
  # the function accepts either a matrix or just the number
  # of hidden types.
  if (length(centers) > 1) {
    K <- dim(centers)[1]
  } else {
    K <- centers
  }
  t1 <- a1$cluster
  T1 <- matrix(NA,dim(X)[1],K)
  for (k in 1:K) {
    T1[,k] <- ifelse(t1==k,1,0)
  }
  
  # determine the initial prior estimate
  g1 <- colMeans(T1)
  
  # loop to calculate the prior and posterior
  diff <- sum(abs(1 - g1))
  i <- 0
  while (diff > tol & i < maxiter) {
    
    # calculate the posterior
    gamma <- t(matrix(rep(g1,dim(X)[1]), nrow=K))
    
    # calculate the likelihood functions
    for (k in 1:K) {
      for (j in 1:dim(X)[2]) {
        h1 <- density(X[t1==k,j],from=min(X),to=max(X))
        h1$y <- h1$y/sum(h1$y)
        gamma[,k] <- 
          gamma[,k]*sapply(c(1:dim(X)[1]), function(x)
            h1$y[which.min((h1$x - X[x,j])^2)])
      }
    }
    gamma <- gamma/rowSums(gamma)
    
    # update the categorization of types
    t1 <- max.col(gamma)
    
    # update the prior estimate
    g2 <- colMeans(gamma)
    
    # check for convergence
    diff <- sum(abs(g1 - g2))
    g1 <- g2
    i <- i + 1
    if (verb) {
      print(diff)
      print(i)
    }
  }
  return(list(g = g2, gamma=gamma, t = t1))
}


centers <- cbind(1 + 0.25*u, 0.5 + 0.1*u)
# columns are number of signals (2 in this case)
# rows are number of types (4 in this case.)
a <- mixmod_fun(X=cbind(x1,x2),centers=centers)

# ---- Mixture Model Estimator in R
mean(x1[a$t==1])

# ---- Mixture Model Estimator in R
mean(x1[a$t==2])

# ---- Mixture Model Estimator in R
mean(x1[a$t==3])

# ---- Mixture Model Estimator in R
mean(x1[a$t==4])

# ---- Twin Reports Data
require(foreign) # package for reading older Stata data sets.
x <- read.dta("pubtwins.dta")

# ---- Twin Reports Data
xf <- x[is.na(x$first)==0,]  # first twin
xs <- x[is.na(x$first)==1,]  # second twin
# educ "Twin1 Education";
# educt "Twin1 Report of Twin2 Education";
# educ_t "Twin2 Education";
# educt_t "Twin2 Report of Twin1 Education";
# the data is written out in pairs for each set of twins.
lm1 <- lm(dlwage ~ deduc, data=xf)
lm2 <- lm(dlwage ~ deduc + duncov + dmaried + dtenure, 
          data=xf)

# ---- Mixture Model Approach to Measurement Error
set.seed(123456789)
yf <- cbind(xf$educ,xf$educt_t)
ys <- cbind(xs$educ,xs$educt_t)
y1 <- rbind(yf,ys)

# ---- Mixture Model Approach to Measurement Error
centers <- matrix(rep(c(12, 14, 16, 18),2), nrow = 4)
b1 <- mixmod_fun(y1,centers,tol=1e-25)

# ---- Estimating Returns to Schooling from Twins
ed <- c(12,14,16,18)
xf$deduc <- b1$gamma[1:340,]%*%ed - b1$gamma[341:680,]%*%ed
# difference in "true" education levels
# for each twin
lm3 <- lm(dlwage ~ deduc, data = xf)
lm4 <- lm(dlwage ~ deduc + duncov + dmaried + dtenure, data=xf)

# ---- Restaurant Employment
Y <- rbind(x3$FT[x3$TIME==1],x3$PT[x3$TIME==1],
           x3$FT[x3$TIME==2],x3$PT[x3$TIME==2])
Y1 <- Y[1:2,is.na(colSums(Y))==0] # period 1
Y2 <- Y[3:4,is.na(colSums(Y))==0] # period 2
treat <- x3$STATE[x3$TIME==1]==1
treat1 <- treat[is.na(colSums(Y))==0]

# ---- Mixture Model Estimation of Restaurant Type
p1 <- c(2,6,2,2,6)
p2 <- c(11,17,17,25,11)
a <- mixmod_fun(X=t(Y1),centers=cbind(p1,p2),tol=1e-15)
a$g

# ---- Heterogeneous Minimum Wage Effect
y_11 <- c(Y1[1,][!treat1 & a$t==1],Y1[1,][treat1 & a$t==1])
# full-time employment for type 1 restaurants 
# prior to the minimum wage increase
y_12 <- c(Y2[1,][!treat1 & a$t==1],Y2[1,][treat1 & a$t==1])
# full-time employment for type 1 restaurants after
# the minimum wage increase.
treat = c(rep(0,length(Y1[1,][!treat1 & a$t==1])),
          rep(1,length(Y1[1,][treat1 & a$t==1])))
did1 <- f_did(rbind(y_11,y_12),treat)
did1[3,3]/did1[1,1]

# ---- Heterogeneous Minimum Wage Effect
y_13 <- c(Y1[2,][!treat1 & a$t==1],Y1[2,][treat1 & a$t==1])
y_14 <- c(Y2[2,][!treat1 & a$t==1],Y2[2,][treat1 & a$t==1])
treat = c(rep(0,length(Y1[2,][!treat1 & a$t==1])),
          rep(1,length(Y1[2,][treat1 & a$t==1])))
did2 <- f_did(rbind(y_13,y_14),treat)
did2[3,3]/did2[1,1]

# ---- Simulation of a Sample
set.seed(123456789)
N <- 10
mu <- -3
sigma <- 5
x <- rnorm(N, mean = mu, sd = sigma)
dens_x <- density(x)

# ---- Simulation of a Sample
mean(x)

# ---- Simulation of a Sample
sd(x)

# ---- Many Imaginary Samples
M <- 500
sample_est <- matrix(NA,M,N)
for (m in 1:M) {
  sample_est[m,] <- rnorm(N, mean = -3, sd = 5)
}

# ---- Law of Large Numbers
set.seed(123456789)
N <- 100000
x <- rnorm(N, mean = -3, sd = 5)
mean(x)

# ---- Central Limit Theorem
M <- 1000
sample_means <- matrix(NA,M,4)
for (m in 1:M) {
  sample_means[m,1] <- mean(rnorm(10, mean = -3, sd = 5))
  sample_means[m,2] <- mean(rnorm(100, mean = -3, sd = 5))
  sample_means[m,3] <- mean(rnorm(1000, mean = -3, sd = 5))
  sample_means[m,4] <- mean(rnorm(10000, mean = -3, sd = 5))
}

# ---- Simulation of Approximate Distributions
M <- 5
N <- 10
sample_means <- matrix(NA,M,2)
x2 <- NULL
for (m in 1:M) {
  x1 <- rnorm(N,mean=mu,sd=sigma)
  sample_means[m,] <- c(mean(x1),sd(x1)/(N)^(.5))
  x2 <- c(x2,x1)
}
x2 <- sort(x2)

# ---- Bootstrap
N <- 10
x1 <- rnorm(N, mean=mu, sd=sigma) 
M <- 1000
bs_mean <- matrix(NA,M,1)
for (m in 1:M) {
  index_bs <- round(runif(N,min=1,max=N))
  bs_mean[m,1] <- mean(x1[index_bs])
}
dens_bs <- density(bs_mean)

# ---- Hypothesis Testing
alpha = 0.05
sd(x)*qnorm(alpha)/sqrt(10)

# ---- Hypothesis Testing
pnorm(sqrt(10)*((-3.49)/sd(x)))

# ---- Determining the Posterior in R
log_norm <- function(x, mu, sigma) {
  z = (x - mu)/sigma
  return(sum(log(dnorm(z)) - log(sigma)))
}
Theta <- 15*c(1:100)/100 - 10
g <- rep(1/100,100) # uniform approximation
h <- sapply(Theta, function(theta) log_norm(x1, theta, 5))
gamma <- exp(h + log(g))/sum(exp(h + log(g)))

# ---- Solving for the Prior in R
Theta = (max(sample_est) - min(sample_est))*c(1:300)/300 + 
  min(sample_est)
H <- matrix(NA,500,300)
for (i in 1:500) {
  x <- sample_est[i,]
  H[i,] <- sapply(c(1:300), function(k) 
    log_norm(x, mean(Theta[k]), 5))
  #print(i)
}

# ---- Solving for the Prior in R
g0 <- rep(1/300,300) 
log_G0 <- log(t(matrix(rep(g0, 500),nrow=300)))
gamma0 <- exp(H + log_G0)/sum(exp(H) + log_G0)
g1 <- colSums(gamma0)/sum(gamma0) # new estimate of prior

# ---- Solving for the Prior in R
log_G1 <- log(t(matrix(rep(g1, 500), nrow=300)))
gamma1 <- exp(H + log_G1)/sum(exp(H + log_G1))
g2 <- colSums(gamma1)/sum(gamma1)

# ---- Solving for the Prior in R
eps <- 1e-3 # small number
g_old <- g1
g_new <- g2
diff <- sum(abs(g_new - g_old))
while (diff > eps) {
  g_old <- g_new
  log_G <- log(t(matrix(rep(g_old,500),nrow=300)))
  gamma <- exp(H + log_G)/sum(exp(H + log_G))
  g_new <- colSums(gamma)/sum(gamma)
  diff <- sum(abs(g_new - g_old))
  #print(diff)
}

# ---- Solving for the Prior in R
J <- 100000
g_dist <- unlist(lapply(c(1:300), function(k) 
  rep(mean(Theta[k]),round(J*g_new[k]))))

# ---- Estimating the Posterior of the Mean
h_x1 <- 
  sapply(c(1:300), function(k) log_norm(x1, Theta[k], 5))
gamma_x1 <- exp(h_x1 + log(g_new))/sum(exp(h_x1 + log(g_new)))

# ---- Estimating the Posterior of the Mean
J <- 100000
g_dist_x1 <- unlist(lapply(c(1:300), function(k) 
  rep(Theta[k],round(J*gamma_x1[k]))))

# ---- Uniform Prior
log_bin <- function(N, p_hat, p) {
  K = round(p_hat*N)
  return(lchoose(N,K) + K*log(p) + (N-K)*log(1-p))
}
# lchoose gives the log of the binomial coefficient.
Theta <- c(1:999)/1000
log_g <- log(rep(1/1000,999))
h_jp <- sapply(Theta, function(theta) log_bin(3,1,theta)) 
gamma_jp <- exp(h_jp + log_g)/sum(exp(h_jp + log_g))
J <- 100000
gamma_dist_jp <- unlist(lapply(c(1:999), function(j) 
    rep(j,round(J*gamma_jp[j]))))
# mean
sum(gamma_jp*Theta)

# ---- Uniform Prior
sum(gamma_jp[342:999])

# ---- Estimating the Prior
M <- 1000
x <- read.csv("bat_ave.csv", as.is = TRUE,nrows=M)
# data set created from Lahman's data.
# limited the observations for computational reasons.
H <- matrix(NA,M,999)
for (m in 1:M) {
  H[m,] <- sapply(Theta, function(theta) 
    log_bin(round(x$AB[m]),x$AVE[m],theta))
  #print(m)
  # sapply uses apply on a vector.
}
log_G <- t(matrix(rep(log_g,M),nrow = 999))
gamma0 <- exp(H + log_G)/sum(exp(H + log_G))
g1 <- colSums(gamma0)/sum(gamma0)

# ---- Estimating the Prior
eps <- 0.001
g_old <- exp(log_g)
g_new <- g1
diff <- sum(abs(g_new - g_old))
while (diff > eps) {
  g_old <- g_new
  Log_G = log(t(matrix(rep(g_old,M),nrow=999)))
  Gamma <- exp(H + Log_G)
  Gamma <- Gamma/rowSums(Gamma)
  g_new <- colSums(Gamma)/sum(Gamma)
  diff <- sum(abs(g_new - g_old))
  #print(diff)
}

# ---- Paciorek’s Posterior
gamma_jp2 <- 
  exp(h_jp + log(g_new))/sum(exp(h_jp + log(g_new)))
J <- 100000
g_dist_mlb <- unlist(lapply(c(1:999), function(j) 
  rep(Theta[j],round(J*g_new[j]))))
# lapply uses apply on a list.
# unlist turns a list into a vector.
gamma_dist_jp2 <- unlist(lapply(c(1:999), function(j) 
  rep(Theta[j],round(J*gamma_jp2[j]))))
# mean
sum(gamma_jp2*Theta)

# ---- Paciorek’s Posterior
sum(gamma_jp2[342:999])

# ---- Vectors
a <- c(1,2,3)  
# "<-" means assign which has a different meaning than "="
b <- c("one","two","three")
a

# ---- Vectors
b

# ---- Vectors
# a + b  
# you cannot use a numerical operator like "+" on a 
# non-numeric object.
d <- c(a,b)
d

# ---- Vectors
# note that the d is a vector of strings.

# ---- Vectors
b <- c(4, 5, 6)
a + b

# ---- Vectors
a*b

# ---- Vectors
a/b

# ---- Vectors
a + 2

# ---- Vectors
a*2

# ---- Vectors
a/2

# ---- Vectors
b <- c(4,5)
a + b

# ---- Vectors
a*b

# ---- Matrices
a <- c(1,2,3)
b <- c(4,5,6)
A <- cbind(a,b)
B <- rbind(a,b)
A

# ---- Matrices
B

# ---- Matrices
is.matrix(A)

# ---- Matrices
t(A)

# ---- Matrices
C <- A + 2
A + C

# ---- Matrices
D <- B*2
B*D

# ---- Matrices
# A*B
# A + B
A^2

# ---- Matrices
A + t(B)

# ---- Matrices
A%*%B

# ---- Matrices
# B%*%A
# t(B)%*%A

# ---- Lists
a_list <- list(a,b)
a_list

# ---- Lists
b_list <- list(a_list,A)
b_list

# ---- Lists
c_list <- list(A,B)
c_list

# ---- Lists
c_list <- c(c("one","two"),c_list)
c_list

# ---- Lists
d_list <- list(c("one","two"),c_list)
d_list

# ---- Data Frames
x <- read.csv("minimum wage.csv", as.is = TRUE)
# as.is = TRUE keeps the data in the same format
# as it was originally.
# note R prefers to change types to factor.
# another option is stringsAsFactors = FALSE.
is.character(x$State)

# ---- Data Frames
is.numeric(x$Minimum.Wage)

# ---- Transforming Objects
as.vector(B)

# ---- Transforming Objects
matrix(c(a,b),nrow=3)

# ---- Transforming Objects
as.matrix(cbind(a,b))

# ---- Transforming Objects
as.list(B)

# ---- Transforming Objects
unlist(a_list)

# ---- Transforming Objects
as.character(A)

# ---- Transforming Objects
as.factor(B)

# ---- Transforming Objects
as.vector(as.numeric(as.character(as.factor(a)))) == a

# ---- Logical Expressions
a==b

# ---- Logical Expressions
A==t(B)

# ---- Logical Expressions
a_list[[1]]==a_list[[2]]

# ---- Logical Expressions
a > b

# ---- Logical Expressions
b > 5

# ---- Logical Expressions
b >= 5

# ---- Logical Expressions
b <= 4

# ---- Logical Expressions
a != b

# ---- Logical Expressions
(b > 4) & a == 3

# ---- Logical Expressions
# (b > 4) && a == 3 (This may have been depricated)
(b > 4) | a == 3

# ---- Logical Expressions
# (b > 4) || a == 3

# ---- Retrieving Information from a Position
a[1]

# ---- Retrieving Information from a Position
b[3]

# ---- Retrieving Information from a Position
A[5]

# ---- Retrieving Information from a Position
A[2,2]

# ---- Retrieving Information from a Position
a[1:2]

# ---- Retrieving Information from a Position
a[-3]

# ---- Retrieving Information from a Position
A[1,]

# ---- Retrieving Information from a Position
A[c(1,5)]

# ---- Retrieving Information from a Position
a[2:length(a)]

# ---- Retrieving Information from a Position
D <- cbind(A,2*A)
D

# ---- Retrieving Information from a Position
D[,3:dim(D)[2]]

# ---- Retrieving Information from a Position
a_list[2]

# ---- Retrieving Information from a Position
a_list[2][2]

# ---- Retrieving Information from a Position
a_list[[2]]

# ---- Retrieving Information from a Position
a_list[[2]][2]

# ---- Retrieving Information from a Position
names(a_list) <- c("first", "second")
a_list$first

# ---- Retrieving Information from a Position
names(a_list)

# ---- Retrieving Information from a Position
names(a_list)[2]

# ---- Retrieving Information from a Position
b_list <- list(a_list,B=B)
b_list

# ---- Retrieving Information from a Position
b_list$B

# ---- Retrieving the Position from the Information
which(a > 2)

# ---- Retrieving the Position from the Information
which(A > 2)

# ---- Retrieving the Position from the Information
which(a_list[[2]] > 2)

# ---- Retrieving the Position from the Information
b[a > 2]

# ---- Retrieving the Position from the Information
B[A > 2]

# ---- Retrieving the Position from the Information
A[,colnames(A)=="b"]

# ---- Retrieving the Position from the Information
d <- c("one", "two", "three", "four")
c("one", "four", "five") %in% d

# ---- Retrieving the Position from the Information
match(a,c(1,2))

# ---- Retrieving the Position from the Information
match(a_list,c(4,5,6))

# ---- Retrieving the Position from the Information
match(a_list,list(c(4,5,6)))

# ---- Retrieving the Position from the Information
match("1",c(3,5,8,1,99))

# ---- Data
set.seed(123456789)
a <- c(1:1000)
b <- c("one","two",NA,4,5:1000)
e <- rnorm(1000)
c <- 2 - 3*a + e 
x <- as.data.frame(cbind(a,b,c))

# ---- Data
x <- as.data.frame(cbind(a,b,c), stringsAsFactors = FALSE)

# ---- Data
x$a <- as.numeric(x$a)
x$c <- as.numeric(x$c)
write.csv(x,"x.csv")

# ---- Missing Values
2 + NA

# ---- Missing Values
2*NA

# ---- Missing Values
2 + c(3,4,6,7,NA)

# ---- Summary Statistics
mean(x$a)

# ---- Summary Statistics
sd(x$a)

# ---- Summary Statistics
quantile(x$a,c(1:5)/5)

# ---- Summary Statistics
# rowMeans(x[,c(1,3)])
colMeans(x[,c(1,3)])

# ---- Summary Statistics
x$d <- NA
x[2:1000,]$d <- c(2:1000)/10
# mean(x$d)
mean(x$d, na.rm = TRUE)

# ---- Regression
x <- read.csv("x.csv", as.is = TRUE)
#summary(x)
lm1 <- lm(c ~ a, data=x)
summary(lm1)[[4]]

# ---- Regression
lm1$coefficients

# ---- Regression
glm1 <- glm(c > -1500 ~ a, family = binomial(link=probit),
            data=x)

# ---- Regression
glm1$coefficients

# ---- Looping in R
# don't do it this way!!!
A <- NULL
start_time <- Sys.time()
for (i in 1:10000) {
  A <- rbind(A,c(i,i+1,i+2))
}
Sys.time() - start_time

# ---- Looping in R
A[400,]

# ---- Looping in R
sum(A)

# ---- Looping in R
# A faster way
A <- matrix(NA,10000,3)
start_time <- Sys.time()
for (i in 1:10000) {
  A[i,] <- c(i,i+1,i+2)
}
Sys.time() - start_time

# ---- Looping in R
A[400,]

# ---- Looping in R
sum(A)

# ---- Looping in R
# An even faster way! (Sometimes)
a <- c(1:10000)
start_time <- Sys.time()
A <- t(matrix(sapply(a, function(x) c(x,x+1,x+2)),nrow = 3))
Sys.time() - start_time

# ---- Looping in R
A[400,]

# ---- Looping in R
sum(A)

# ---- If Else
a <- c(1,2,3,4,5)
b <- ifelse(a==3,82,a)
a

# ---- If Else
b

# ---- If Else
A <- "Chris"
# A <- "Write Your Name Here"
if (A=="Chris") {
  print("Hey Chris")
} else {
  print(paste("Hey",A))
}

# ---- Functions
y <- x[,c(2,4)]
apply(y, 2, mean)

# ---- Functions
colMeans(y)

# ---- Functions
b <- c(1:dim(y)[1])
summary(sapply(b, function(x) sum(y[x,])), digits = 2)

# ---- Functions
summary(rowSums(y), digits = 2)

# ---- Functions
my_mean <- function(x) {
  if (is.numeric(x)) {
    return(mean(x, na.rm = TRUE))
  }
  else return("Not Numeric!")
}

my_mean(x$b)

# ---- Functions
my_mean(x$a)

# ---- Functions
my_mean(c(x$a,NA,mean(x$a)))

# ---- Functions
lm_iv <- function(Y_in, X_in, Z_in = X_in, Reps = 100, 
                  min_in = 0.05, max_in = 0.95) {
  # takes in the y variable, x explanatory variables
  # and the z variables if available.
  # defaults: Z_in = X_in,
  # Reps = 100, min_in = 0.05, max_in = 0.95
  
  # Set up 
  index_na <- is.na(rowSums(cbind(Y_in,X_in,Z_in)))
  Yt <- as.matrix(Y_in[index_na==0])
  Xt <- as.matrix(cbind(1,X_in))
  Xt <- Xt[index_na==0,]
  Zt <- as.matrix(cbind(1,Z_in))
  Zt <- Zt[index_na==0,]
  # turns the inputs into matrices
  # removes observations with any missing values
  # add column of 1s to X and Z
  
  # Bootstrap
  r <- c(1:Reps)
  ibs <- sapply(r, function(x) 
      round(runif(N_temp, min = 1, max = N_temp)))
  bs_temp <- sapply(ibs, function(x) 
    solve(t(Zt[ibs,])%*%Xt[ibs,])%*%t(Zt[ibs,])%*%Yt[ibs])
    
  # Present results
  res_temp <- matrix(NA,dim(Xt)[2],4)
  res_temp[,1] <- colMeans(bs_temp)
  for (j in 1:dim(Xt)[2]) {
    res_temp[j,2] <- sd(bs_temp[,j])
    res_temp[j,3] <- quantile(bs_temp[,j],min_in)
    res_temp[j,4] <- quantile(bs_temp[,j],max_in)
  }
  colnames(res_temp) <- 
    c("coef","sd",as.character(min_in),as.character(max_in))
  return(res_temp)
}

# ---- optim()
f_ols <- function(par_in, Y_in, X_in) {
  beta <- par_in
  Y_in <- as.matrix(Y_in)
  X_in <- as.matrix(cbind(1,X_in))
  if (length(beta)==dim(X_in)[2]) {
    return(mean((Y_in - X_in%*%beta)^2, na.rm = TRUE))
  } 
  else {
    return("The number of parameters doesn't match.")
  }
}


lm_ols <- optim(par=c(2,-3),fn=f_ols,Y_in=x$c,X_in=x$a)
lm_ols

# ---- optim()
lm(x$c ~ x$a)
