# ---- 12.5.2 Subsampling-based algorithms
####### CMC and SDLD #######
#### Simulation
rm(list = ls()); set.seed(10101)
library(mvtnorm); library(MCMCpack)
library(ggplot2); library(dplyr)
library(parallel); library(GGally)

# ---- 12.5.2 Subsampling-based algorithms
### Generate correlated covariates
genCovMat <- function(K, rho = 0.4) {
    Sigma0 <- matrix(1, K, K)
    for (i in 2:K) {
        for (j in 1:(i - 1)) {
            Sigma0[i, j] <- runif(1, -rho, rho)^(i - j)
        }
    }
    Sigma0 <- Sigma0 * t(Sigma0)
    diag(Sigma0) <- 1
    return(Sigma0)
}
### Simulate logistic regression data
simulate_logit_data <- function(K, N, beta_true) {
    Sigma0 <- genCovMat(K)
    X <- rmvnorm(N, mean = rep(0, K), sigma = Sigma0)
    linpred <- X %*% beta_true
    p <- 1 / (1 + exp(-linpred))
    y <- rbinom(N, 1, p)
    list(y = y, X = X)
}
### Parameters
K <- 10
N <- 100000
beta_true <- rep(0.5, K)
B <- 5
batch_prop <- 0.01
Prior_prec <- 0.1
n_iter <- 2000
burnin <- 500
stepsize <- 1e-4
k_target1 <- 4  # beta5
k_target2 <- 5  # beta5
ks <- k_target1:k_target2
#--- Simulate data
sim_data <- simulate_logit_data(K, N, beta_true)
y <- sim_data$y
X <- scale(sim_data$X)
### Run MCMCpack logit
df <- as.data.frame(X)
colnames(df) <- paste0("X", 1:K)
df$y <- y
formula <- as.formula(paste("y ~", paste(colnames(df)[1:K], collapse = " + "), "-1"))
posterior_mh <- MCMClogit(formula, data = df, b0 = 0, B0 = Prior_prec,
burnin = burnin, mcmc = n_iter)
full_posterior <- as.matrix(posterior_mh)[, 1:K]
#### CMC
### Split data
batch_ids <- split(1:N, sort(rep(1:B, length.out = N)))
### Function to run MCMC on a subset
mcmc_batch <- function(batch_index, X, y, n_iter, burnin) {
    ids <- batch_ids[[batch_index]]
    X_b <- X[ids, ]
    y_b <- y[ids]
    mcmc_out <- MCMClogit(y_b ~ X_b - 1, burnin = burnin, mcmc = n_iter, verbose = 0, b0 = 0, B0 = Prior_prec * (1/B))
    return(mcmc_out)
}
### Run in parallel
cl <- makeCluster(B)
clusterExport(cl, c("X", "y", "batch_ids", "n_iter", "burnin", "mcmc_batch", "Prior_prec", "B"))
clusterEvalQ(cl, library(MCMCpack))

# ---- 12.5.2 Subsampling-based algorithms
chains <- parLapply(cl, 1:B, function(b) mcmc_batch(b, X, y, n_iter, burnin))
stopCluster(cl)
# Stack MCMC results
posteriors <- lapply(chains, function(x) x[, 1:K])
# CMC posteriors
equal_cmc <- Reduce("+", posteriors) / B
invvar_cmc <- {
    vars <- lapply(posteriors, function(x) apply(x, 2, var))
    weights <- lapply(vars, function(v) 1 / v)
    weights_sum <- Reduce("+", weights)
    weighted_post <- Reduce("+", Map(function(x, w) sweep(x, 2, w, "*"), posteriors, weights))
    sweep(weighted_post, 2, weights_sum, "/")
}
invmat_cmc <- {
    covs <- lapply(posteriors, cov)      
    invs <- lapply(covs, solve)           
    weight_sum <- Reduce("+", invs)                     
    consensus <- matrix(NA, nrow = n_iter, ncol = K)
    for (i in 1:n_iter) {
        draws <- lapply(posteriors, function(p) matrix(p[i, ], ncol = 1))
        weighted_sum <- Reduce("+", Map(function(w, d) w %*% d, invs, draws))
        consensus[i, ] <- as.vector(solve(weight_sum, weighted_sum))  
    }
    consensus
}
# Combine all for plotting
build_df <- function(mat, method) {
    df <- as.data.frame(mat)
    colnames(df) <- paste0("x", ks)
    df$method <- method
    return(df)
}
df_full <- build_df(full_posterior[,ks], "overall")
df_equal <- build_df(equal_cmc[,ks], "equal")
df_scalar <- build_df(invvar_cmc[,ks], "scalar")
df_matrix <- build_df(invmat_cmc[,ks], "matrix")
df_plot <- rbind(df_full, df_matrix, df_scalar, df_equal)
# Plot
ggpairs(df_plot, aes(color = method, fill = method, alpha = 0.4), upper = list(continuous = GGally::wrap("density", alpha = 0.4)), lower = list(continuous = GGally::wrap("density", alpha = 0.4)), diag = list(continuous = GGally::wrap("densityDiag", alpha = 0.4)))

# ---- 12.5.2 Subsampling-based algorithms
#### SGLD
SGLD_step <- function(beta, y, X, stepsize, batch_size, prior_var = 10) {
    N <- nrow(X);   K <- length(beta)
    ids <- sample(1:N, size = batch_size, replace = FALSE)
    grad <- rep(0, K)
    for (i in ids) {
        xi <- X[i, ]
        eta <- sum(xi * beta)
        pi <- 1 / (1 + exp(-eta))
        grad_i <- -(y[i] - pi) * xi
        grad <- grad + grad_i
    }
    grad <- grad / batch_size * N
    grad <- grad + beta / prior_var
    noise <- rnorm(K, 0, sqrt(stepsize))
    beta_new <- beta - 0.5 * stepsize * grad + noise
    return(beta_new)
}
### SGLD algorithm
run_SGLD <- function(y, X, stepsize, batch_prop, n_iter, burnin, beta_init = NULL) {
    N <- nrow(X)
    K <- ncol(X)
    batch_size <- round(batch_prop * N)
    beta_mat <- matrix(0, n_iter + burnin, K)
    beta_mat[1, ] <- if (is.null(beta_init)) rep(0, K) else beta_init
    for (s in 2:(n_iter + burnin)) {
        beta_mat[s, ] <- SGLD_step(beta_mat[s - 1, ], y, X, stepsize, batch_size)
    }
    beta_mat[(burnin + 1):(n_iter + burnin), ]
}
### Run SGLD
posterior_sgld <- run_SGLD(y = y, X = X, stepsize, batch_prop, n_iter, burnin)
### Compare densities for beta5
df_plot <- data.frame(
value = c(posterior_sgld[, k_target2], posterior_mh[, k_target2]),
method = rep(c("SGLD", "MCMC"), each = n_iter)
)
ggplot(df_plot, aes(x = value, fill = method, color = method)) + geom_density(alpha = 0.4) + geom_vline(xintercept = beta_true[k_target2], linetype = "dashed", color = "black") + labs(title = expression(paste("Posterior density of ", beta[5])), x = expression(beta[5]), y = "Density") + theme_minimal()
