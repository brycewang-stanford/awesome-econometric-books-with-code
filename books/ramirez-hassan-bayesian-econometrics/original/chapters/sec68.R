# ---- 6.8 Tobit model
rm(list = ls()); set.seed(010101)
Data <- read.csv("https://raw.githubusercontent.com/besmarter/BSTApp/refs/heads/master/DataApp/1ValueFootballPlayers.csv", sep = ",", header = TRUE, quote = "")
attach(Data)

# ---- 6.8 Tobit model
y <- log(ValueCens) 
X <- cbind(1, Perf, Age, Age2, NatTeam, Goals, Exp, Exp2)
k <- dim(X)[2]
N <- dim(X)[1]
# Hyperparameters
d0 <- 0.001; a0 <- 0.001
b0 <- rep(0, k); c0 <- 1000; B0 <- c0*diag(k)
B0i <- solve(B0)
# MCMC parameters
mcmc <- 50000
burnin <- 10000
tot <- mcmc + burnin
thin <- 1
# Posterior distributions using packages: MCMCpack sets the model in terms of the precision matrix
posterior  <- MCMCpack::MCMCtobit(y~X-1, b0=b0, B0 = B0i, c0 = a0, d0 = d0, burnin = burnin, mcmc = mcmc, thin = thin, below = 13.82, above = Inf)
summary(coda::mcmc(posterior))

# ---- 6.8 Tobit model
# Gibbs sampling functions
XtX <- t(X)%*%X
PostBeta <- function(Yl, sig2){
    Bn <- solve(B0i + sig2^(-1)*XtX)
    bn <- Bn%*%(B0i%*%b0 + sig2^(-1)*t(X)%*%Yl)
    Beta <- MASS::mvrnorm(1, bn, Bn)
    return(Beta)
}
PostYl <- function(Beta, sig2, L, U, i){
    Ylmean <- X[i,]%*%Beta
    if(y[i] == L){
        Yli <- truncnorm::rtruncnorm(1, a = -Inf, b = L, mean = Ylmean, sd = sig2^0.5)
    }else{
        if(y[i] == U){
            Yli <- truncnorm::rtruncnorm(1, a = U, b = Inf, mean = Ylmean, sd = sig2^0.5)
        }else{
            Yli <- y[i]
        }
    }
    return(Yli)
}
PostSig2 <- function(Beta, Yl){
    an <- a0 + length(y)
    dn <- d0 + t(Yl - X%*%Beta)%*%(Yl - X%*%Beta)
    sig2 <- invgamma::rinvgamma(1, shape = an/2, rate = dn/2)
    return(sig2)
}
PostBetas <- matrix(0, mcmc+burnin, k); Beta <- rep(0, k)
PostSigma2 <- rep(0, mcmc+burnin); sig2 <- 1
L <- log(1000000); U <- Inf
# create progress bar in case that you want to see iterations progress
pb <- txtProgressBar(min = 1, max = tot, style = 3)
for(s in 1:tot){
    Yl <- sapply(1:N, function(i){PostYl(Beta = Beta, sig2 = sig2, L = L, U = U, i)})
    Beta <- PostBeta(Yl = Yl, sig2 = sig2)
    sig2 <- PostSig2(Beta = Beta, Yl = Yl) 
    PostBetas[s,] <- Beta; PostSigma2[s] <- sig2
    setTxtProgressBar(pb, s)
}

# ---- 6.8 Tobit model
close(pb)

# ---- 6.8 Tobit model
keep <- seq((burnin+1), tot, thin)
PosteriorBetas <- PostBetas[keep,]
colnames(PosteriorBetas) <- c("Intercept", "Perf", "Age", "Age2", "NatTeam", "Goals", "Exp", "Exp2")
summary(coda::mcmc(PosteriorBetas))

# ---- 6.8 Tobit model
summary(coda::mcmc(PostSigma2[keep]))
