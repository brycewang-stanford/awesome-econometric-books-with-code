# ---- Listing 5.1/5.2: Download stock prices
p = read.csv('stocks.csv')
y = apply(log(p),2,diff)
portfolio_value = 1000 
p = 0.01

# ---- Listing 5.3/5.4: Univariate HS
y1 = y[,1]                     # select one asset
ys = sort(y1)                  # sort returns
op = ceiling(length(y1)*p)     # p percent smallest, rounded up
VaR1 = -ys[op]*portfolio_value
print(VaR1)

# ---- Listing 5.5/5.6: Multivariate HS
w = matrix(c(0.3,0.2,0.5))   # vector of portfolio weights
yp = y %*% w                 # obtain portfolio returns
yps = sort(yp)
VaR2 = -yps[op]*portfolio_value
print(VaR2)

# ---- Listing 5.7/5.8: Univariate ES
ES1 = -mean(ys[1:op])*portfolio_value
print(ES1)

# ---- Listing 5.9/5.10: Normal VaR
sigma = sd(y1) # estimate volatility
VaR3 = -sigma * qnorm(p) * portfolio_value
print(VaR3)

# ---- Listing 5.11/5.12: Portfolio normal VaR
sigma = sqrt(t(w) %*% cov(y) %*% w)[1] # portfolio volatility
VaR4 = -sigma * qnorm(p)*portfolio_value
print(VaR4)

# ---- Listing 5.13/5.14: Student-t VaR
library(QRM)
scy1 = (y1)*100                     # scale the returns 
res = fit.st(scy1) 
sigma1 = unname(res$par.ests['sigma']/100)  # rescale the volatility
nu = unname(res$par.ests['nu'])
VaR5 = - sigma1 * qt(df=nu,p=p) *  portfolio_value
print(VaR5)

# ---- Listing 5.15/5.16: Normal ES
sigma = sd(y1)
ES2 = sigma*dnorm(qnorm(p))/p * portfolio_value
print(ES2)

# ---- Listing 5.17/5.18: Direct integration ES
VaR = -qnorm(p)
integrand = function(q){q*dnorm(q)}
ES = -sigma*integrate(integrand,-Inf,-VaR)$value/p*portfolio_value
print(ES)

# ---- Listing 5.19/5.20: MA normal VaR
WE=20
for (t in seq(length(y1)-5,length(y1))){
  t1=t-WE+1
  window= y1[t1:t] # estimation window
  sigma=sd(window)
  VaR6 = -sigma * qnorm(p) * portfolio_value
  print(VaR6)
}

# ---- Listing 5.21/5.22: EWMA VaR
lambda = 0.94
s11 = var(y1)             # initial variance, using unconditional
for (t in 2:length(y1)){ 
  s11 = lambda * s11  + (1-lambda) * y1[t-1]^2
}
VaR7 = -qnorm(p) * sqrt(s11) * portfolio_value
print(VaR7)

# ---- Listing 5.23/5.24: Three-asset EWMA VaR
s = cov(y)                        # initial covariance
for (t in 2:dim(y)[1]){
  s = lambda*s + (1-lambda)*y[t-1,] %*% t(y[t-1,])
}
sigma = sqrt(t(w) %*% s %*% w)[1] # portfolio vol
VaR8 = -sigma * qnorm(p) * portfolio_value
print(VaR8)

# ---- Listing 5.25/5.26: Univariate GARCH
library(rugarch)
spec = ugarchspec(variance.model = list( garchOrder = c(1, 1)),
                  mean.model = list( armaOrder = c(0,0),include.mean = FALSE))
res = ugarchfit(spec = spec, data = y1, solver = "hybrid")
omega = res@fit$coef['omega']
alpha = res@fit$coef['alpha1']
beta = res@fit$coef['beta1']
sigma2 = omega + alpha * tail(y1,1)^2 + beta * tail(res@fit$var,1)  
VaR9 = -sqrt(sigma2) * qnorm(p) * portfolio_value 
names(VaR9)="VaR"
print(VaR9)
