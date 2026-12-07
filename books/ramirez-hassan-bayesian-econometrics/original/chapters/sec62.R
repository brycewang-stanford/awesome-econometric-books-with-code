# ---- 6.2 The logit model
########################## Logit: Simulation ##########################
# Simulate data
rm(list = ls())
set.seed(010101)
N <- 10000 # Sample size
B <- c(0.5, 0.8, -1.2) # Population location parameters
x2 <- rnorm(N) # Regressor
x3 <- rnorm(N) # Regressor
X <- cbind(1, x2, x3) # Regressors
XB <- X%*%B
PY <- exp(XB)/(1 + exp(XB)) # Probability of Y = 1
Y <- rbinom(N, 1, PY) # Draw Y's
table(Y) # Frequency

# ---- 6.2 The logit model
# write.csv(cbind(Y, x2, x3), file = "DataSimulations/LogitSim.csv") # Export data
# MCMC parameters
iter <- 5000; burnin <- 1000; thin <- 5; tune <- 1
# Hyperparameters
K <- dim(X)[2] 
b0 <- rep(0, K)
c0 <- 1000
B0 <- c0*diag(K)
B0i <- solve(B0)
# Posterior distributions using packages: MCMCpack sets the model in terms of the precision matrix
RegLog <- MCMCpack::MCMClogit(Y~X-1, mcmc = iter, burnin = burnin, thin = thin, b0 = b0, B0 = B0i, tune = tune)
summary(RegLog)

# ---- 6.2 The logit model
# Posterior distributions programming the Metropolis-Hastings algorithm
MHfunc <- function(y, X, b0 = rep(0, dim(X)[2] + 1), B0 = 1000*diag(dim(X)[2] + 1), tau = 1, iter = 6000, burnin = 1000, thin = 5){
    Xm <- cbind(1, X) # Regressors
    K <- dim(Xm)[2] # Number of location parameters
    BETAS <- matrix(0, iter + burnin, K) # Space for posterior chains
    Reg <- glm(y ~ Xm - 1, family = binomial(link = "logit")) # Maximum likelihood estimation
    BETA <- Reg$coefficients # Maximum likelihood parameter estimates 
    tot <- iter + burnin # Total iterations M-H algorithm
    COV <- vcov(Reg) # Maximum likelihood covariance matrix
    COVt <- tau^2*solve(solve(B0) + solve(COV)) # Covariance matrix for the proposal distribution
    Accep <- rep(0, tot) # Space for calculating the acceptance rate
    # Create progress bar in case that you want to see iterations progress
    pb <- txtProgressBar(min = 1, max = tot, style = 3)
    for(it in 1:tot){
        BETAc <- BETA + MASS::mvrnorm(n = 1, mu = rep(0, K), Sigma = COVt) # Candidate location parameter
        likecand <- sum((Xm%*%BETAc) * Y - apply(Xm%*%BETAc, 1, function(x) log(1 + exp(x)))) # Log likelihood for the candidate
        likepast <- sum((Xm%*%BETA) * Y - apply((Xm%*%BETA), 1, function(x) log(1 + exp(x)))) # Log likelihood for the actual draw
        priorcand <- (-1/2)*crossprod((BETAc - b0), solve(B0))%*%(BETAc - b0) # Log prior for candidate
        priorpast <- (-1/2)*crossprod((BETA - b0), solve(B0))%*%(BETA - b0) # Log prior for actual draw
        alpha <- min(1, exp((likecand + priorcand) - (likepast + priorpast))) #Probability of selecting candidate
        u <- runif(1) # Decision rule for selecting candidate
        if(u < alpha){
            BETA <- BETAc # Changing reference for candidate if selected
            Accep[it] <- 1 # Indicator if the candidate is accepted
        } 
        BETAS[it, ] <- BETA # Saving draws
        setTxtProgressBar(pb, it)
    }
    close(pb)
    keep <- seq(burnin, tot, thin)
    return(list(Bs = BETAS[keep[-1], ], AceptRate = mean(Accep[keep[-1]])))
}
Posterior <- MHfunc(y = Y, X = cbind(x2, x3), iter = iter, burnin = burnin, thin = thin) # Running our M-H function changing some default parameters.

# ---- 6.2 The logit model
paste("Acceptance rate equal to", round(Posterior$AceptRate, 2), sep = " ")

# ---- 6.2 The logit model
"Acceptance rate equal to 0.46"

# ---- 6.2 The logit model
PostPar <- coda::mcmc(Posterior$Bs)
# Names
colnames(PostPar) <- c("Cte", "x1", "x2")
# Summary posterior draws
summary(PostPar)

# ---- 6.2 The logit model
# Trace and density plots
plot(PostPar)

# ---- 6.2 The logit model
# Autocorrelation plots
coda::autocorr.plot(PostPar)

# ---- 6.2 The logit model
# Convergence diagnostics
coda::geweke.diag(PostPar)

# ---- 6.2 The logit model
coda::raftery.diag(PostPar,q=0.5,r=0.05,s = 0.95)

# ---- 6.2 The logit model
coda::heidel.diag(PostPar)
