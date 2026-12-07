# ---- Listing 5.1/5.2: Download stock prices
import numpy as np
from scipy import stats
p = np.loadtxt('stocks.csv',delimiter=',',skiprows=1)
p = p[:,[0,1]]      # consider two stocks
y1 = np.diff(np.log(p[:,0]), n=1, axis=0)
y2 = np.diff(np.log(p[:,1]), n=1, axis=0)
y = np.stack([y1,y2], axis = 1)
T = len(y1)
value = 1000 # portfolio value
p = 0.01 # probability

# ---- Listing 5.3/5.4: Univariate HS
from math import ceil
ys = np.sort(y1) # sort returns
op = ceil(T*p)    # p percent smallest
VaR1 = -ys[op - 1] * value
print(VaR1)

# ---- Listing 5.5/5.6: Multivariate HS
w = [0.3, 0.7]               # vector of portfolio weights
yp = np.squeeze(np.matmul(y, w)) # portfolio returns
yps = np.sort(yp)
VaR2= -yps[op - 1] * value
print(VaR2)

# ---- Listing 5.7/5.8: Univariate ES
ES1 = -np.mean(ys[:op]) * value
print(ES1)

# ---- Listing 5.9/5.10: Normal VaR
sigma = np.std(y1, ddof=1) # estimate volatility
VaR3 = -sigma * stats.norm.ppf(p) * value 
print(VaR3)

# ---- Listing 5.11/5.12: Portfolio normal VaR
sigma = np.sqrt(np.mat(w)*np.mat(np.cov(y,rowvar=False))*np.transpose(np.mat(w)))[0,0]
VaR4 = -sigma * stats.norm.ppf(p) * value 
print(VaR4)

# ---- Listing 5.13/5.14: Student-t VaR
scy1 = y1 * 100         # scale the returns
res = stats.t.fit(scy1)
sigma = res[2]/100      # rescale volatility
nu = res[0]
VaR5 = -sigma*stats.t.ppf(p,nu)*value
print(VaR5)

# ---- Listing 5.15/5.16: Normal ES
sigma = np.std(y1, ddof=1)
ES2 = sigma * stats.norm.pdf(stats.norm.ppf(p)) / p * value
print(ES2)

# ---- Listing 5.17/5.18: Direct integration ES
from scipy.integrate import quad
VaR = -stats.norm.ppf(p)
integrand = lambda q: q * stats.norm.pdf(q)
ES = -sigma * quad(integrand, -np.inf, -VaR)[0] / p * value
print(ES)

# ---- Listing 5.19/5.20: MA normal VaR
WE = 20
for t in range(T-5,T+1):
    t1 = t-WE
    window = y1[t1:t]      # estimation window
    sigma = np.std(window, ddof=1)
    VaR6 = -sigma*stats.norm.ppf(p)*value
    print (VaR6)

# ---- Listing 5.21/5.22: EWMA VaR
lmbda = 0.94
s11 = np.var(y1[0:30], ddof = 1)     # initial variance
for t in range(1, T):
    s11 = lmbda*s11 + (1-lmbda)*y1[t-1]**2
VaR7 = -np.sqrt(s11)*stats.norm.ppf(p)*value
print(VaR7)

# ---- Listing 5.23/5.24: Two-asset EWMA VaR
s = np.cov(y, rowvar = False)
for t in range(1,T):
    s = lmbda*s+(1-lmbda)*np.transpose(np.asmatrix(y[t-1,:]))*np.asmatrix(y[t-1,:])
sigma = np.sqrt(np.mat(w)*s*np.transpose(np.mat(w)))[0,0]
VaR8 = -sigma * stats.norm.ppf(p) * value
print(VaR8)

# ---- Listing 5.25/5.26: GARCH VaR
from arch import arch_model 
am = arch_model(y1, mean = 'Zero', vol='Garch', p=1, o=0, q=1, dist='Normal', rescale = False)
res = am.fit(update_freq=5, disp = "off")
omega = res.params.loc['omega']
alpha = res.params.loc['alpha[1]']
beta = res.params.loc['beta[1]']
sigma2 = omega + alpha*y1[T-1]**2 + beta * res.conditional_volatility[-1]**2
VaR9 = -np.sqrt(sigma2) * stats.norm.ppf(p) * value
print(VaR9)
