# ---- Listing 0.1: Entering and Printing Data
x = 10             # assign x the value 10
print(x)           # print x

# ---- Listing 0.2: Vectors, Matrices and Sequences
y = c(1,3,5,7,9)          # create vector using c()
print(y)
print(y[3])               # calling 3rd element (R indices start at 1)
print(dim(y))             # gives NULL since y is a vector, not a matrix
print(length(y))          # as expected, y has length 5
v = matrix(nrow=2,ncol=3) # fill a 2 x 3 matrix with NaN values (default)
print(dim(v))             # as expected, v is size (2,3)
w = matrix(c(1,2,3),nrow=6,ncol=3) # repeats matrix twice by rows, thrice by columns
print(w)
s = 1:10                  # s is a list of integers from 1 to 10 inclusive
print(s)

# ---- Listing 0.3: Basic Summary Statistics
y=matrix(c(3.1,4.15,9))
sum(y)         # sum of all elements of y
prod(y)        # product of all elements of y
max(y)         # maximum value of y
min(y)         # minimum value of y
range(y)       # min, max value of y
mean(y)        # arithmetic mean
median(y)      # median
var(y)         # variance
cov(y)         # covar matrix = variance for single vector
cor(y)         # corr matrix = [1] for single vector
sort(y)        # sorting in ascending order
log(y)         # natural log

# ---- Listing 0.4: Calculating Moments
library(moments)
mean(y)      # mean
var(y)       # variance
sd(y)        # unbiased standard deviation, by default
skewness(y)  # skewness
kurtosis(y)  # kurtosis

# ---- Listing 0.5: Basic Matrix Operations
z = matrix(c(1,2,3,4),2,2)   # z is a 2 x 2 matrix
x = matrix(c(1,2),1,2)       # x is a 1 x 2 matrix
z %*% t(x)                   # this evaluates to a 2 x 1 matrix
rbind(z,x)                   # "stacking" z and x vertically
cbind(z,t(x))                # "stacking z and x' horizontally

# ---- Listing 0.6: Statistical Distributions
q = seq(from = -3, to = 3, length = 7)     # specify a set of values
p = seq(from = 0.1, to = 0.9, length = 9)  # specify a set of probabilities
qnorm(p, mean = 0, sd = 1)                 # element-wise inverse Normal quantile
pt(q, df = 4)                              # element-wise cdf under Student-t(4)
dchisq(q, df = 2)                          # element-wise pdf under Chisq(2)
x = rt(100, df = 5)                        # Sampling 100 times from TDist with 5 df
y = rnorm(50, mean = 0, sd = 1)            # Sampling 50 times from a standard normal 
library(MASS)
res = fitdistr(x, densfun = "normal")      # Fitting x to normal dist
print(res)

# ---- Listing 0.7: Statistical Tests
library(tseries)
x = rt(500, df = 5)                            # Create hypothetical dataset x
jarque.bera.test(x)                            # Jarque-Bera test for normality
Box.test(x, lag = 20, type = c("Ljung-Box"))   # Ljung-Box test for serial correlation

# ---- Listing 0.8: Time Series
x = rt(60, df = 5)  # Create hypothetical dataset x
par(mfrow=c(1,2), pty='s')
acf(x,20)           # autocorrelation for lags 1:20
pacf(x,20)          # partial autocorrelation for lags 1:20

# ---- Listing 0.9: Loops and Functions
for (i in 3:7)        # iterates through [3,4,5,6,7]
    print(i^2)      
X = 10
if (X %% 3 == 0) {
    print("X is a multiple of 3")
} else {
    print("X is not a multiple of 3")
}
excess_kurtosis = function(x, excess = 3){ # note: excess optional, default=3
    m4 = mean((x-mean(x))^4)
    excess_kurt = m4/(sd(x)^4) - excess
    excess_kurt
}
x = rt(60, df = 5)                         # Create hypothetical dataset x
excess_kurtosis(x)

# ---- Listing 0.10: Basic Graphs
y = rnorm(50, mean = 0, sd = 1)
par(mfrow=c(2,2)) # sets up space for subplots
barplot(y)        # bar plot
plot(y,type='l')  # line plot
hist(y)           # histogram
plot(y)           # scatter plot

# ---- Listing 0.11: Miscellaneous Useful Functions
x = 8.0
print(typeof(x))
x = as.integer(x)
print(typeof(x))
