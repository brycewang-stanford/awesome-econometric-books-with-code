# ---- 6.7 Negative binomial model
rm(list = ls())
set.seed(010101)
N <- 2000 # Sample size
x1 <- runif(N); x2 <- rnorm(N)
X <- cbind(1, x1, x2); k <- dim(X)[2]; B <- rep(1, k)
alpha <- 1.2; gamma <- exp(alpha); lambda <- exp(X%*%B)
y <- rnbinom(N, mu = lambda, size = gamma)
# log likelihood
logLik <- function(par){
    alpha <- par[1]; beta <- par[2:(k+1)]
    gamma <- exp(alpha)
    lambda <- exp(X%*%beta)
    logLikNB <- sum(sapply(1:N, function(i){dnbinom(y[i], size = gamma, mu = lambda[i], log = TRUE)}))
    return(-logLikNB)
}
# Parameters: Proposal
par0 <- rep(0.5, k+1)
res.optim <- suppressWarnings(optim(par0, logLik, method="BFGS", hessian=TRUE))
res.optim$par

# ---- 6.7 Negative binomial model
res.optim$convergence

# ---- 6.7 Negative binomial model
Covar <- solve(res.optim$hessian) 
CovarBetas <- Covar[2:(k+1),2:(k+1)]
VarAlpha <- Covar[1:1]
# Hyperparameters: Priors
B0 <- 1000*diag(k); b0 <- rep(0, k)
alpha0 <- 0.5; delta0 <- 0.1
# Metropolis-Hastings function 
MHfunction <- function(iter, sbeta, salpha){
    Beta <- rep(0, k);  Acept1 <- NULL; Acept2 <- NULL
    BetasPost <- matrix(NA, iter, k); alpha <- 1
    alphaPost <- rep(NA, iter); par <- c(alpha, Beta)
    pb <- txtProgressBar(min = 1, max = iter, style = 3)
    for(s in 1:iter){
        LogPostBeta <- -logLik(par) + dgamma(alpha, shape = alpha0, scale = delta0, log = TRUE) + mvtnorm::dmvnorm(Beta, mean = b0, sigma = B0, log = TRUE)
        BetaC <- c(MASS::mvrnorm(1, mu = Beta, Sigma = sbeta^2*CovarBetas))
        parC <- c(alpha, BetaC)
        LogPostBetaC <- -logLik(parC) + dgamma(alpha, shape = alpha0, scale = delta0, log = TRUE) +  mvtnorm::dmvnorm(BetaC, mean = b0, sigma = B0, log = TRUE)
        alpha1 <- min(exp((LogPostBetaC - mvtnorm::dmvnorm(BetaC, mean = Beta, sigma = sbeta^2*CovarBetas, log = TRUE))-(LogPostBeta - mvtnorm::dmvnorm(Beta, mean = Beta, sigma = sbeta^2*CovarBetas, log = TRUE))),1)
        u1 <- runif(1)
        if(u1 <= alpha1){Acept1i <- 1; Beta <- BetaC}else{
            Acept1i <- 0; Beta <- Beta
        }
        par <- c(alpha, Beta)
        LogPostBeta <- -logLik(par) + dgamma(alpha, shape = alpha0, scale = delta0, log = TRUE) + mvtnorm::dmvnorm(Beta, mean = b0, sigma = B0, log = TRUE)
        alphaC <- rnorm(1, mean = alpha, sd = salpha*VarAlpha^0.5)
        parC <- c(alphaC, Beta)
        LogPostBetaC <- -logLik(parC) + dgamma(alphaC, shape = alpha0, scale = delta0, log = TRUE) +  mvtnorm::dmvnorm(Beta, mean = b0, sigma = B0, log = TRUE)
        alpha2 <- min(exp((LogPostBetaC - dnorm(alphaC, mean = alpha, sd = salpha*VarAlpha^0.5, log = TRUE))-(LogPostBeta - dnorm(alpha, mean = alpha, sd = salpha*VarAlpha^0.5, log = TRUE))),1)
        u2 <- runif(1)
        if(u2 <= alpha2){Acept2i <- 1; alpha <- alphaC}else{
            Acept2i <- 0; alpha <- alpha
        }
        
        BetasPost[s, ] <- Beta; alphaPost[s] <- alpha
        Acept1 <- c(Acept1, Acept1i); Acept2 <- c(Acept2, Acept2i)
        setTxtProgressBar(pb, s)
    }
    close(pb)
    AcepRateBeta <- mean(Acept1); AcepRateAlpha <- mean(Acept2)
    Results <- list(AcepRateBeta = AcepRateBeta, AcepRateAlpha = AcepRateAlpha, BetasPost = BetasPost, alphaPost = alphaPost)
    return(Results)
}
# MCMC parameters
mcmc <- 10000
burnin <- 1000
thin <- 5
iter <- mcmc + burnin
keep <- seq(burnin, iter, thin)
sbeta <- 2.93/sqrt(k); salpha <- 2.93
# Run M-H
ResultsPost <- MHfunction(iter = iter, sbeta = sbeta, salpha = salpha)

# ---- 6.7 Negative binomial model
ResultsPost$AcepRateBeta

# ---- 6.7 Negative binomial model
ResultsPost$AcepRateAlpha

# ---- 6.7 Negative binomial model
summary(coda::mcmc(ResultsPost$BetasPost[keep[-1], ]))

# ---- 6.7 Negative binomial model
summary(coda::mcmc(ResultsPost$alphaPost[keep[-1]]))
