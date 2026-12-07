# ---- 8.2 ARMA processes
rm(list = ls())
set.seed(010101)
DataIntRate <- read.csv("https://raw.githubusercontent.com/besmarter/BSTApp/refs/heads/master/DataApp/16INTDEF.csv", sep = ",", header = TRUE, quote = "")
attach(DataIntRate)

# ---- 8.2 ARMA processes
yt <- diff(i3); ytlag <- dplyr::lag(yt, n = 1)
T <- length(yt)
Xt <- cbind(diff(inf), diff(def)); Xtlag <- dplyr::lag(Xt, n = 1)
K <- dim(Xt)[2] + 1
Reg <- lm(yt ~ ytlag + I(Xt[,-1] - Xtlag))
SumReg <- summary(Reg); SumReg

# ---- 8.2 ARMA processes
PostSig2 <- function(Beta, Phi){
    Xstar<- matrix(NA, T-1, K - 1)
    ystar <- matrix(NA, T-1, 1)
    for(t in 2:T){
        Xstar[t-1,] <- Xt[t,] - Phi*Xt[t-1,]
        ystar[t-1,] <- yt[t] - Phi*yt[t-1]
    }
    Xstar <- cbind(1, Xstar)
    an <- T - 1 + a0
    dn <- d0 + t(ystar - Xstar%*%Beta)%*%(ystar - Xstar%*%Beta) + t(Beta - b0)%*%B0i%*%(Beta - b0)
    sig2 <- invgamma::rinvgamma(1, shape = an/2, rate = dn/2)
    return(sig2)
}
PostBeta <- function(sig2, Phi){
    Xstar<- matrix(NA, T-1, K - 1)
    ystar <- matrix(NA, T-1, 1)
    for(t in 2:T){
        Xstar[t-1,] <- Xt[t,] - Phi*Xt[t-1,]
        ystar[t-1,] <- yt[t] - Phi*yt[t-1]
    }
    Xstar <- cbind(1, Xstar)
    XtXstar <- t(Xstar)%*%Xstar
    Xtystar <- t(Xstar)%*%ystar
    Bn <- solve(B0i + XtXstar)
    bn <- Bn%*%(B0i%*%b0 + Xtystar)
    Beta <- MASS::mvrnorm(1, bn, sig2*Bn)
    return(Beta)
}
PostPhi <- function(sig2, Beta){
    u <- yt - cbind(1,Xt)%*%Beta
    U <- u[-T]
    ustar <- u[-1]
    UtU <- t(U)%*%U
    Utu <- t(U)%*%ustar
    Phin <- solve(Phi0i + sig2^(-1)*UtU)
    phin <- Phin%*%(Phi0i%*%phi0 + sig2^(-1)*Utu)
    Phi <- truncnorm::rtruncnorm(1, a = -1, b = 1, mean = phin, sd = Phin^0.5)
    return(Phi)
}
# Hyperparameters
d0 <- 0.01; a0 <- 0.01
b0 <- rep(0, K); c0 <- 1; 
B0 <- c0*diag(K); B0i <- solve(B0)
phi0 <- 0; Phi0 <- 1; Phi0i <- 1/Phi0
# MCMC parameters
mcmc <- 15000
burnin <- 5000
tot <- mcmc + burnin
thin <- 1
PostBetas <- matrix(0, mcmc+burnin, K)
PostSigma2s <- rep(0, mcmc+burnin)
PostPhis <- rep(0, mcmc+burnin)
Beta <- rep(0, K); Phi <- 0
sig2 <- SumReg$sigma^2; Phi <- SumReg$coefficients[2,1]
Beta <- SumReg$coefficients[c(1,3,4),1]
pb <- txtProgressBar(min = 0, max = tot, style = 3)

# ---- 8.2 ARMA processes
for(s in 1:tot){
    sig2 <- PostSig2(Beta = Beta, Phi = Phi)
    PostSigma2s[s] <- sig2
    Beta <- PostBeta(sig2 = sig2, Phi = Phi)
    PostBetas[s,] <- Beta
    Phi <- PostPhi(sig2 = sig2, Beta = Beta)
    PostPhis[s] <- Phi
    setTxtProgressBar(pb, s)
}

# ---- 8.2 ARMA processes
close(pb)

# ---- 8.2 ARMA processes
keep <- seq((burnin+1), tot, thin)
PosteriorBetas <- coda::mcmc(PostBetas[keep,])
summary(PosteriorBetas)

# ---- 8.2 ARMA processes
PosteriorSigma2 <- coda::mcmc(PostSigma2s[keep])
summary(PosteriorSigma2)

# ---- 8.2 ARMA processes
PosteriorPhi <- coda::mcmc(PostPhis[keep])
summary(PosteriorPhi)

# ---- 8.2 ARMA processes
dfBinf <- as.data.frame(PosteriorBetas[,2])
# Basic density
library(ggplot2)
p <- ggplot(dfBinf, aes(x=var1)) + 
geom_density(color="darkblue", fill="lightblue") +
geom_vline(aes(xintercept=mean(var1)), color="blue", linetype="dashed", linewidth=1) +
geom_vline(aes(xintercept=quantile(var1, 0.025)), color="red", linetype="dashed", linewidth=1) +
geom_vline(aes(xintercept=quantile(var1, 0.975)), color="red", linetype="dashed", linewidth=1) +
labs(title="Density effect of inflation on interest rate", x="Effect of inflation", y = "Density")
p

# ---- 8.2 ARMA processes
rm(list = ls()); set.seed(010101)
T <- 200; mu <- 0.5 
phi1 <- 0.5; phi2 <- 0.3; sig <- 0.5
Ey <- mu/(1-phi1-phi2); Sigy <- sig*((1-phi2)/(1-phi2-phi1^2-phi2*phi1^2-phi2^2+phi2^3))^0.5 
y <- rnorm(T, mean = Ey, sd = Sigy)
e <- rnorm(T, mean = 0, sd = sig)
for(t in 3:T){
    y[t] <- mu + phi1*y[t-1] + phi2*y[t-2] + e[t]
}
mean(y); sd(y)

# ---- 8.2 ARMA processes
y <- ts(y, start=c(1820, 1), frequency=1)
plot(y)

# ---- 8.2 ARMA processes
iter <- 10000; burnin <- 5000; thin <- 1; tot <- iter + burnin
library(bayesforecast)

# ---- 8.2 ARMA processes
sf1 <- bayesforecast::stan_sarima(y, order = c(2, 0, 0), prior_mu0 = normal(0, 1),
prior_ar = normal(0, 1), prior_sigma0 = inverse.gamma(0.01/2, 0.01/2),
seasonal = c(0, 0, 0), iter = tot, warmup = burnin, chains = 1)

# ---- 8.2 ARMA processes
keep <- seq(burnin+1, tot, thin)
Postmu <- sf1[["stanfit"]]@sim[["samples"]][[1]][["mu0"]][keep]
Postsig <- sf1[["stanfit"]]@sim[["samples"]][[1]][["sigma0"]][keep]
Postphi1 <- sf1[["stanfit"]]@sim[["samples"]][[1]][["ar0[1]"]][keep]
Postphi2 <- sf1[["stanfit"]]@sim[["samples"]][[1]][["ar0[2]"]][keep]
Postdraws <- coda::mcmc(cbind(Postmu, Postsig, Postphi1, Postphi2))
summary(Postdraws)

# ---- 8.2 ARMA processes
# Simulation AR(2)
rm(list = ls()); set.seed(010101); T <- 1000; K <- 4 
mu <- 0.5; phi1 <- 0.5; phi2 <- 0.3; sig <- 0.5 
Ey <- mu/(1-phi1-phi2); Sigy <- sig*((1-phi2)/(1-phi2-phi1^2-phi2*phi1^2-phi2^2+phi2^3))^0.5 
y <- rnorm(T, mean = Ey, sd = Sigy); e <- rnorm(T, mean = 0, sd = sig)
for(t in 3:T){
    y[t] <- mu + phi1*y[t-1] + phi2*y[t-2] + e[t]
}
# Hyperparameters
d0 <- 0.01; a0 <- 0.01; mu0 <- 0; MU0 <- 1
phi0 <- c(0, 0); Phi0 <- diag(2)
# Log posterior multiply by -1 to use optim
LogPost <- function(theta, y){
    mu <- theta[1]; phi1 <- theta[2]; phi2 <- theta[3]
    tau <- theta[4]; sig2 <- exp(tau); logLik <- NULL
    for(t in 3:T){
        logLikt <- dnorm(y[t], mean = mu + phi1*y[t-1] + phi2*y[t-2], sd = sig2^0.5, log = TRUE)
        logLik <- c(logLik, logLikt)
    }
    logLik <- sum(logLik)
    logPrior <- dnorm(mu, mean = mu0, sd = MU0^0.5, log = TRUE) + dnorm(phi1, mean = phi0[1], sd = Phi0[1,1]^0.5, log = TRUE) + dnorm(phi2, mean = phi0[2], sd = Phi0[2,2]^0.5, log = TRUE) + invgamma::dinvgamma(sig2, shape = a0/2, rate = d0/2, log = TRUE)
    logPosterior <- logLik + logPrior + tau
    return(-logPosterior) # Multiply by -1 to minimize using optim
}
theta0 <- c(mean(y), 0, 0, var(y))
Opt <- optim(theta0, LogPost, y = y, hessian = TRUE)
theta0 <- Opt$par; VarPost <- solve(Opt$hessian)
# Gradient log posterior
GradientTheta <- function(theta, y){
    mu <- theta[1]; phi1 <- theta[2]; phi2 <- theta[3]
    tau <- theta[4]; sig2 <- exp(tau); SumLik <- matrix(0, 3, 1)
    SumLik2 <- NULL
    for(t in 3:T){
        xt <- matrix(c(1, y[t-1], y[t-2]), 3, 1)
        SumLikt <- (y[t] - (mu + phi1*y[t-1] + phi2*y[t-2]))*xt
        SumLik2t <- (y[t] - (mu + phi1*y[t-1] + phi2*y[t-2]))^2
        SumLik <- rowSums(cbind(SumLik, SumLikt))
        SumLik2 <- sum(SumLik2, SumLik2t)
    }
    Grad_mu <- SumLik[1]/sig2 - (1/MU0)*(mu - mu0)
    Grad_phi1 <- SumLik[2]/exp(tau) - 1/Phi0[1,1]*(phi1 - phi0[1])
    Grad_phi2 <- SumLik[3]/exp(tau) - 1/Phi0[2,2]*(phi2 - phi0[2])
    Grad_tau <- -(T-2)/2 + SumLik2/(2*exp(tau)) - (a0/2 + 1) + d0/(2*exp(tau)) + 1 
    Grad <- c(Grad_mu, Grad_phi1, Grad_phi2, Grad_tau)
    return(Grad)
}
# Hamiltonian Monte Carlo function
HMC <- function(theta, y, epsilon, M){
    L <- ceiling(1/epsilon)
    Minv <- solve(M); thetat <- theta
    K <- length(thetat)
    mom <- t(mvtnorm::rmvnorm(1, rep(0, K), M))
    logPost_Mom_t <- -LogPost(thetat, y) +  mvtnorm::dmvnorm(t(mom), rep(0, K), M, log = TRUE)  
    for(l in 1:L){
        if(l == 1 | l == L){
            mom <- mom + 0.5*epsilon*GradientTheta(theta, y)
            theta <- theta + epsilon*Minv%*%mom
        }else{
            mom <- mom + epsilon*GradientTheta(theta, y)
            theta <- theta + epsilon*Minv%*%mom
        }
    }
    logPost_Mom_star <- -LogPost(theta, y) +  mvtnorm::dmvnorm(t(mom), rep(0, K), M, log = TRUE)  
    alpha <- min(1, exp(logPost_Mom_star-logPost_Mom_t))
    u <- runif(1)
    if(u <= alpha){
        thetaNew <- c(theta)
    }else{
        thetaNew <- thetat
    }
    rest <- list(theta = thetaNew, Prob = alpha)
    return(rest)
}
# Posterior draws
S <- 1000; burnin <- 1000; thin <- 2; tot <- S + burnin
thetaPost <- matrix(NA, tot, K)
ProbAccept <- rep(NA, tot)
theta0 <- c(mean(y), 0, 0, exp(var(y))) 
M <- solve(VarPost); epsilon0 <- 0.1
pb <- txtProgressBar(min = 0, max = tot, style = 3)

# ---- 8.2 ARMA processes
for(s in 1:tot){
    epsilon <- runif(1, 0, 2*epsilon0)
    L <- ceiling(1/epsilon)
    HMCs <- HMC(theta = theta0, y, epsilon, M) 
    theta0 <- HMCs$theta 
    thetaPost[s,] <- HMCs$theta
    ProbAccept[s] <- HMCs$Prob
    setTxtProgressBar(pb, s)
}

# ---- 8.2 ARMA processes
close(pb)

# ---- 8.2 ARMA processes
keep <- seq((burnin+1), tot, thin)
thetaF <- coda::mcmc(thetaPost[keep,])
summary(thetaF)

# ---- 8.2 ARMA processes
summary(exp(thetaF[,K]))

# ---- 8.2 ARMA processes
ProbAcceptF <- coda::mcmc(ProbAccept[keep])
summary(ProbAcceptF)
