# ---- 4.1.1 Stationary stochastic processes
rho = 0.9 
rhoVec = (rho)^(1:10) 
ts.plot(rhoVec, type="h", lwd=2, col="blue", xlab="Lag j", 
        ylab=expression(rho[j]))

# ---- 4.1.1 Stationary stochastic processes
set.seed(123)
y = rnorm(250)

# ---- 4.1.1 Stationary stochastic processes
ts.plot(y,main="Gaussian White Noise Process",xlab="time",
        ylab="y(t)", col="blue", lwd=2)
abline(h=0)

# ---- 4.1.1 Stationary stochastic processes
set.seed(123)
y = rnorm(60, mean=0.01, sd=0.05)
ts.plot(y,main="GWN Process for Monthly Continuously Compounded Returns",
        xlab="time",ylab="r(t)", col="blue", lwd=2)
abline(h=c(0,0.01,-0.04,0.06), lwd=2, 
       lty=c("solid","solid","dotted","dotted"), 
       col=c("black", "red", "red", "red"))

# ---- 4.1.1 Stationary stochastic processes
set.seed(123) 
y = (1/sqrt(3))*rt(250, df=3) 
ts.plot(y, main="Independent White Noise Process", xlab="time", ylab="y(t)",         
        col="blue", lwd=2) 
abline(h=0)

# ---- 4.1.2 Non-Stationary processes
set.seed(123)
e = rnorm(250)
y.dt = 0.1*seq(1,250) + e
ts.plot(y.dt, lwd=2, col="blue", main="Deterministic Trend + Noise")
abline(a=0, b=0.1)

# ---- 4.1.2 Non-Stationary processes
set.seed(321)
e = rnorm(250)
y.rw = cumsum(e)
ts.plot(y.rw, lwd=2, col="blue", main="Random Walk")
abline(h=0)

# ---- 4.2.1.1 Cross covariance and correlation matrices
library(mvtnorm) 
Sigma = matrix(c(4, 1, 1, 1), 2, 2) 
set.seed(123) 
Y = rmvnorm(250, sigma=Sigma) 
colnames(Y) = c("Y1", "Y2") 
ts.plot(Y, lwd=2, col=c("black", "blue")) 
abline(h=0)
legend("topleft", legend=c("Y1", "Y2"), 
       lwd=2, col=c("black", "blue"), lty=1)

# ---- 4.3.1.1 MA(1) Model
n.obs = 250 
mu = 1 
theta = 0.9 
sigma.e = 1 
set.seed(123) 
e = rnorm(n.obs, sd = sigma.e) 
y = rep(0, n.obs) 
y[1] = mu + e[1] 
for (i in 2:n.obs) {   
    y[i] = mu + e[i] + theta*e[i-1] 
}
head(y, n=3)

# ---- 4.3.1.1 MA(1) Model
set.seed(123) 
e = rnorm(n.obs, sd = sigma.e) 
em1 = c(0, e[1:(n.obs-1)]) 
y = mu + e + theta*em1 
head(y, n=3)

# ---- 4.3.1.1 MA(1) Model
args(arima.sim)

# ---- 4.3.1.1 MA(1) Model
ma1.model = list(ma=0.9)
set.seed(123)
y = mu + arima.sim(model=ma1.model, n=250, 
                   n.start=1, start.innov=0) 
head(y, n=3)

# ---- 4.3.1.1 MA(1) Model
ma1.acf = ARMAacf(ar=0, ma=0.9, lag.max=10)
ma1.acf

# ---- 4.3.1.1 MA(1) Model
par(mfrow=c(2,1))
ts.plot(y,main="MA(1) Process: mu=1, theta=0.9",
xlab="time",ylab="y(t)", col="blue", lwd=2)
abline(h=c(0,1))
plot(0:10, ma1.acf,type="h", col="blue", lwd=2,
main="ACF for MA(1): theta=0.9",xlab="lag",ylab="rho(j)")
abline(h=0)

# ---- 4.3.1.1 MA(1) Model
par(mfrow=c(1,1))

# ---- 4.3.2.1 AR(1) Model
phi = 0.9 
mu = 1 
sigma.e = 1 
n.obs = 250 
y = rep(0, n.obs)
set.seed(123) 
e = rnorm(n.obs, sd=sigma.e) 
y[1] = mu + e[1]  
for (i in 2:n.obs) {
     y[i] = mu + phi*(y[i-1] - mu) + e[i] 
} 
head(y, 3)

# ---- 4.3.2.1 AR(1) Model
y = mu + stats::filter(e, phi, method="recursive") 
head(y, 3)

# ---- 4.3.2.1 AR(1) Model
ar1.model = list(ar=0.9)
mu = 1
set.seed(123)
y = mu + arima.sim(model=ar1.model,n=250,n.start=1, start.innov=0)
head(y, 3)

# ---- 4.3.2.1 AR(1) Model
ar1.acf = ARMAacf(ar = 0.9, ma = 0, lag.max = 10)
