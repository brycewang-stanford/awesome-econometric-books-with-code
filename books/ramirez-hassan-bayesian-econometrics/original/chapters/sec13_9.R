# ---- 13.9 General Bayes posteriors
rm(list = ls()); set.seed(10101)
# Load data
df <- read.csv("https://raw.githubusercontent.com/BEsmarter-consultancy/BSTApp/refs/heads/master/DataApp/401k.csv",
sep = ",", header = TRUE, quote = "")
# Attach variables
attach(df)

# ---- 13.9 General Bayes posteriors
y <- net_tfa/1000    # Outcome: net financial assets
x <- as.vector(p401) # Endogenous regressor: participation
w <- as.matrix(cbind(age, inc, fsize, educ, marr, twoearn, db, pira, hown))  # Exogenous regressors
z <- as.matrix(e401)  # Instrument: eligibility (NO intercept here)
library(quantreg)

# ---- 13.9 General Bayes posteriors
tau <- 0.5 
QuanReg <- rq(y ~ p401 + age + inc + fsize + educ + marr + twoearn + db + pira + hown, tau = tau, data = df)
summary(QuanReg)

# ---- 13.9 General Bayes posteriors
Reg <- MCMCpack::MCMCquantreg(y ~ x + w, data = df, tau = tau)
BayesExo <- summary(Reg)
LossFunct <- function(par, tau, y, z, x, w){
    n <- length(y)
    X <- cbind(1, x, w)
    Z <- cbind(1, z, w)
    Ind <- as.numeric(y <= X%*%par) 
    gn <- colMeans((tau - Ind) * Z)
    Wni <- lapply(1:n, function(i) {Z[i,] %*% t(Z[i,])}) 
    Wn <- 1 / (tau * (1 - tau)) * solve(Reduce("+", Wni)/n)
    Ln <- - 0.5 * n * t(gn) %*% Wn %*% gn
    return(Ln)
}
par0 <- colMeans(Reg)
LossFunct(par = par0, tau = tau, y = y, z = z, x = x, w = w)

# ---- 13.9 General Bayes posteriors
# ----- MH using Ln -----
k <- length(par0); b0 <- rep(0, k); B0 <- 1000*diag(k)
S <- 10000; burnin <- 10000; thin <- 1; tot <- S + burnin
BETA <- matrix(NA, tot, k); accept <- logical(tot)
SIGMA <- diag(BayesExo[["statistics"]][,2]); tune <- 2.4 / sqrt(k)
BETA[1,] <- par0
LL <- LossFunct(par = BETA[1,], tau = tau, y = y, z = z, x = x, w = w)
pb <- txtProgressBar(min=0, max=tot, style=3)

# ---- 13.9 General Bayes posteriors
for(s in 2:tot){
    cand <- BETA[s-1,] + MASS::mvrnorm(1, rep(0, k), tune*SIGMA)
    LLc  <- LossFunct(par = cand, tau = tau, y = y, z = z, x = x, w = w)
    priorRat <- mvtnorm::dmvnorm(cand, b0, B0, log=TRUE) -
    mvtnorm::dmvnorm(BETA[s-1,], b0, B0, log=TRUE)
    loga <- (LLc - LL) + priorRat
    if (is.finite(loga) && log(runif(1)) <= loga) {
        BETA[s,] <- cand; LL <- LLc; accept[s] <- TRUE
    } else {
        BETA[s,] <- BETA[s-1,]; accept[s] <- FALSE
    }
    if (s <= burnin && s %% 100 == 0) {    
        acc <- mean(accept[(s-99):s])
        if (acc > 0.35) tune <- tune * 1.25
        if (acc < 0.15) tune <- tune / 1.25
    }
    setTxtProgressBar(pb, s)
}

# ---- 13.9 General Bayes posteriors
close(pb)

# ---- 13.9 General Bayes posteriors
cat("\nAcceptance rate:", mean(accept), "\n")

# ---- 13.9 General Bayes posteriors
keep <- seq(burnin, tot, by = thin)
cat("\nAcceptance rate:", mean(accept[keep]), "\n")

# ---- 13.9 General Bayes posteriors
post <- BETA[keep, , drop=FALSE]   # posterior draws in scaled space
colnames(post) <- c("Int", "p401", "age", "inc", "fsize", "educ", "marr", "twoearn", "db", "pira", "hown")
# Posterior summaries
post_mean <- colMeans(post)
post_ci   <- apply(post, 2, quantile, c(0.025, 0.975))
round(post_mean, 3); round(post_ci, 3)
