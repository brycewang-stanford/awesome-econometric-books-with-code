# ---- 6.10 Bayesian bootstrap regression
rm(list = ls()); set.seed(010101)
#--- Data
N <- 1000; x1 <- runif(N); x2 <- rnorm(N)
X <- cbind(1, x1, x2); B <- c(1, 1, 1); sig2 <- 1
y <- as.numeric(X %*% B + rnorm(N, 0, sqrt(sig2)))
data <- data.frame(y, x1, x2)

#--- Bayesian bootstrap (Rubin) for OLS coefficients
BB <- function(S, df, alpha = 1) {
    N <- nrow(df)
    Betas <- matrix(NA_real_, nrow = S, ncol = 3)
    colnames(Betas) <- c("(Intercept)", "x1", "x2")
    pb <- txtProgressBar(min = 1, max = S, style = 3)
    for (s in 1:S) {
        # One Dirichlet weight vector over the N observations
        w <- as.numeric(LaplacesDemon::rdirichlet(1, rep(alpha, N)))
        # Weighted least squares = Bayesian bootstrap draw of the OLS functional
        fit <- lm(y ~ x1 + x2, data = df, weights = w)
        Betas[s, ] <- coef(fit)
        setTxtProgressBar(pb, s)
    }
    close(pb)
    return(Betas)
}
S <- 10000
BBs <- BB(S = S, df = data, alpha = 1)

# ---- 6.10 Bayesian bootstrap regression
summary(coda::mcmc(BBs))
