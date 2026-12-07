# ---- Listing 0.2: Vectors, Matrices and Sequences
y = [1,3,5,7,9]       # lists in square brackets are stored as arrays
print(y)
print(y[2])           # 3rd element (Python indices start at 0)
print(len(y))         # as expected, y has length 5
import numpy as np    # NumPy: Numeric Python package
v = np.full([2,3], np.nan) # create a 2x3 matrix with NaN values
print(v)           
print(v.shape)        # as expected, v is size (2,3)
w = np.tile([1,2,3], (3,2)) # repeats thrice by rows, twice by columns
print(w)
s = range(10)         # an iterator from 0 to 9
print([x for x in s]) # return  elements using list comprehension

# ---- Listing 0.3: Basic Summary Statistics
import numpy as np
y = [3.14, 15, 9.26, 5]
print(sum(y))          # sum of all elements of y
print(max(y))          # maximum value of y
print(min(y))          # minimum value of y
print(np.mean(y))      # arithmetic mean
print(np.median(y))    # median
print(np.var(y))       # population variance
print(np.cov(y))       # covar matrix = sample variance for single vector
print(np.corrcoef(y))  # corr matrix = [1] for single vector
print(np.sort(y))      # sort in ascending order
print(np.log(y))       # natural log

# ---- Listing 0.4: Calculating Moments
from scipy import stats
print(np.mean(y))                        # mean
print(np.var(y))                         # variance
print(np.std(y, ddof = 1))               # ddof = 1 for unbiased standard deviation
print(stats.skew(y))                     # skewness
print(stats.kurtosis(y, fisher = False)) # fisher = False gives Pearson definition

# ---- Listing 0.5: Basic Matrix Operations
z = np.matrix([[1, 2], [3, 4]])                   # z is a 2 x 2 matrix
x = np.matrix([1, 2])                             # x is a 1 x 2 matrix
print(z * np.transpose(x))                        # this evaluates to a 2 x 1 matrix          
b = np.concatenate((z,x), axis = 0)               # "stacking" z and x vertically
print(b)
c = np.concatenate((z,np.transpose(x)), axis = 1) # "stacking" z and x horizontally
print(c)

# ---- Listing 0.6: Statistical Distributions
q = np.arange(-3,4,1)        # specify a set of values, syntax arange(min, exclusive-max, step)
p = np.arange(0.1,1.0,0.1)   # specify a set of probabilities
print(stats.norm.ppf(p))     # element-wise inverse Normal quantile
print(stats.t.cdf(q,4))      # element-wise cdf under Student-t(4)
print(stats.chi2.pdf(q,2))   # element-wise pdf under Chisq(2)
x = np.random.standard_t(df=5, size=100)   # Sampling 100 times from TDist with 5 df
y = np.random.normal(size=50)              # Sampling 50 times from a standard normal 
res = stats.norm.fit(x)                    # Fitting x to normal dist
print(res)                                 # First element is mean, second sd

# ---- Listing 0.7: Statistical Tests
from statsmodels.stats.diagnostic import acorr_ljungbox
x = np.random.standard_t(df=5, size=500)  # Create dataset x
print(stats.jarque_bera(x))               # Jarque-Bera test - prints statistic and p-value
print(acorr_ljungbox(x, lags=20))         # Ljung-Box test - prints array of statistics and p-values

# ---- Listing 0.8: Time Series
import statsmodels.api as sm
import matplotlib.pyplot as plt
y = np.random.standard_t(df = 5, size = 60)   # Create hypothetical dataset y
q1 = sm.tsa.stattools.acf(y, nlags=20)        # autocorrelation for lags 1:20
plt.bar(x = np.arange(1,len(q1)), height = q1[1:])
plt.show()
plt.close()
q2 = sm.tsa.stattools.pacf(y, nlags=20)       # partial autocorr for lags 1:20
plt.bar(x = np.arange(1,len(q2)), height = q2[1:])
plt.show()
plt.close()

# ---- Listing 0.9: Loops and Functions
for i in range(3,8):      # NOTE: range(start, end), end excluded
    print(i**2)           # range(3,8) iterates through [3,4,5,6,7)
X = 10
if X % 3 == 0:
    print("X is a multiple of 3")
else:
    print("X is not a multiple of 3")
def excess_kurtosis(x, excess = 3):        # note: excess optional, default = 3
    m4=np.mean((x-np.mean(x))**4)          # note: exponentiation in Python uses **
    excess_kurt=m4/(np.std(x)**4)-excess
    return excess_kurt
x = np.random.standard_t(df=5,size=60)     # Create hypothetical dataset x
print(excess_kurtosis(x))

# ---- Listing 0.10: Basic Graphs
y = np.random.normal(size = 50)
z = np.random.standard_t(df = 4, size = 50)
plt.subplot(2,2,1)
plt.bar(range(len(y)), y);
plt.subplot(2,2,2)
plt.plot(y);
plt.subplot(2,2,3)
plt.hist(y);
plt.subplot(2,2,4)
plt.scatter(y,z);

# ---- Listing 0.11: Miscellaneous Useful Functions
x = 8.0
print(type(x))
x = int(x)
print(type(x))
