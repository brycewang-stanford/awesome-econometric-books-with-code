# ---- 13.4 Instrumental variables (IV)
rm(list = ls()); set.seed(10101)
library(dplyr)
# Simulate data
Nc111 <- 9663
c111 <- cbind(rep(1, Nc111), rep(1, Nc111), rep(1, Nc111)) 
Nc110 <- 12
c110 <- cbind(rep(1, Nc110), rep(1, Nc110), rep(0, Nc110)) 
Nn101 <- 2385
n101 <- cbind(rep(1, Nn101), rep(0, Nn101), rep(1, Nn101)) 
Nn100 <- 34
n100 <- cbind(rep(1, Nn100), rep(0, Nn100), rep(0, Nn100)) 
Ncn001 <- 11514
cn001 <- cbind(rep(0, Ncn001), rep(0, Ncn001), rep(1, Ncn001)) 
Ncn000 <- 74
cn000 <- cbind(rep(0, Ncn000), rep(0, Ncn000), rep(0, Ncn000)) 

mydata <- rbind(c111, c110, n101, n100, cn001, cn000)
mydata <- data.frame(Z = mydata[,1], D = mydata[,2], Y = mydata[,3])
N <- dim(mydata)[1]
attach(mydata)

# Sampling function C (type)
SampleType <- function(z, d, y, wc, nc0, nn0){
    if(z == 1 & d == 0){
        pc <- 0
    }else{
        if(z == 1 & d == 1){
            pc <- 1
        }else{
            if(y == 1){
                pc <- (wc * nc0) / (wc * nc0 +  (1 - wc) * nn0)
            }else{
                pc <- (wc * (1 - nc0)) / (wc * (1 - nc0) +  (1 - wc) * (1 - nn0))
            }
        }
    }
    rbinom(1, 1, prob = pc) # 1: Complier/ 0: Never taker
}
z = 0; d = 0; y = 0; wc = 0.8; nc0 = 0.9; nn0 = 0.05
SampleType(z = z, d = d, y = y, wc = wc, nc0 = nc0, nn0 = nn0)

# ---- 13.4 Instrumental variables (IV)
Clat <- sapply(1:N, function(i){SampleType(z = Z[i], d = D[i], y = Y[i], wc = wc, nc0 = nc0, nn0 = nn0)})
# Gibbs sampler
a0 <- 1; b0 <- 1 # Hyperparameters beta priors
burnin <- 500; S <- 2000; tot <- S + burnin 
PosteriorDraws <- matrix(NA, tot, 5)
pb <- txtProgressBar(min = 0, max = tot, style = 3)

# ---- 13.4 Instrumental variables (IV)
for(s in 1:tot){
    dataLat <- cbind(mydata, Clat)
    Nc011 <- sum(dataLat$Z == 0 & dataLat$Clat == 1 & dataLat$Y == 1)
    Nc010 <- sum(dataLat$Z == 0 & dataLat$Clat == 1 & dataLat$Y == 0)
    Nn001 <- sum(dataLat$Z == 0 & dataLat$Clat == 0 & dataLat$Y == 1)
    Nn000 <- sum(dataLat$Z == 0 & dataLat$Clat == 0 & dataLat$Y == 0)
    Nc <- sum(Clat == 1)
    Nn <- sum(Clat == 0)
    wc <- rbeta(1, 1 + Nc, 1 + Nn)
    nc1 <- rbeta(1, 1 + Nc111, 1 + Nc110)
    nn1 <- rbeta(1, 1 + Nn101, 1 + Nn100)
    nc0 <- rbeta(1, 1 + Nc011, 1 + Nc010)
    nn0 <- rbeta(1, 1 + Nn001, 1 + Nn000)
    Clat <- sapply(1:N, function(i){SampleType(z = Z[i], d = D[i], y = Y[i], wc = wc, nc0 = nc0, nn0 = nn0)})
    PosteriorDraws[s, ] <- c(wc, nc1, nc0, nn1, nn0)
    setTxtProgressBar(pb, s)
}

# ---- 13.4 Instrumental variables (IV)
close(pb)

# ---- 13.4 Instrumental variables (IV)
keep <- seq((burnin+1), tot)
LATE <- PosteriorDraws[keep, 2] - PosteriorDraws[keep, 3]
LATEmean <- mean(LATE)
LATEci <- quantile(LATE, c(0.025, 0.975))

# Plot posterior distribution of CATE
hist(LATE, breaks = 40, freq = FALSE,
main = "Posterior Distribution of CACE",
xlab = "CACE", col = "lightblue", border = "white")
abline(v = LATEmean, col = "red", lwd = 2)
abline(v = LATEci, col = "darkgreen", lty = 2, lwd = 2)

legend("topright", legend = c("Posterior Mean", "95% Credible Interval"),
col = c("red", "darkgreen"), lwd = 2, lty = c(1, 2),
bty = "n", cex = 0.8)  # Smaller legend using cex

# ---- 13.4 Instrumental variables (IV)
######## Imposing exclusion restrictions #########
PosteriorDrawsER <- matrix(NA, tot, 4)
pb <- txtProgressBar(min = 0, max = tot, style = 3)

# ---- 13.4 Instrumental variables (IV)
for(s in 1:tot){
    dataLat <- cbind(mydata, Clat)
    Nc011 <- sum(dataLat$Z == 0 & dataLat$Clat == 1 & dataLat$Y == 1)
    Nc010 <- sum(dataLat$Z == 0 & dataLat$Clat == 1 & dataLat$Y == 0)
    Nn01 <- sum(dataLat$Clat == 0 & dataLat$Y == 1)
    Nn00 <- sum(dataLat$Clat == 0 & dataLat$Y == 0)
    Nc <- sum(Clat == 1)
    Nn <- sum(Clat == 0)
    wc <- rbeta(1, 1 + Nc, 1 + Nn)
    nc1 <- rbeta(1, 1 + Nc111, 1 + Nc110)
    nn <- rbeta(1, 1 + Nn01, 1 + Nn00)
    nc0 <- rbeta(1, 1 + Nc011, 1 + Nc010)
    Clat <- sapply(1:N, function(i){SampleType(z = Z[i], d = D[i], y = Y[i], wc = wc, nc0 = nc0, nn0 = nn)})
    PosteriorDrawsER[s, ] <- c(wc, nc1, nc0, nn)
    setTxtProgressBar(pb, s)
}

# ---- 13.4 Instrumental variables (IV)
close(pb)

# ---- 13.4 Instrumental variables (IV)
keep <- seq((burnin+1), tot)
LATEER <- PosteriorDrawsER[keep, 2] - PosteriorDrawsER[keep, 3]
LATEERmean <- mean(LATEER)
LATEERci <- quantile(LATEER, c(0.025, 0.975))
# Plot posterior distribution of LATE
hist(LATEER, breaks = 40, freq = FALSE, main = "Posterior Distribution of LATE: Exclusion restrictions", xlab = "LATE", col = "lightblue", border = "white")
abline(v = LATEERmean, col = "red", lwd = 2)
abline(v = LATEERci, col = "darkgreen", lty = 2, lwd = 2)
legend("topright", legend = c("Posterior Mean", "95% Credible Interval"), col = c("red", "darkgreen"), lwd = 2, lty = c(1, 2), bty = "n", cex = 0.8)

# ---- 13.4 Instrumental variables (IV)
rm(list = ls()); set.seed(10101)
library(coda); library(ggplot2)
mydata <- read.csv("https://raw.githubusercontent.com/BEsmarter-consultancy/BSTApp/refs/heads/master/DataApp/401k.csv", sep = ",", header = TRUE, quote = "")
# Attach variables
attach(mydata)

# ---- 13.4 Instrumental variables (IV)
y <- net_tfa/1000  # Outcome: net financial assets
x <- as.vector(p401) # Endogenous regressor: participation
w <- as.matrix(cbind(1, age, inc, fsize, educ, marr, twoearn, db, pira, hown))  # Exogenous regressors with intercept
z <- as.matrix(e401)  # Instrument: eligibility (NO intercept here)
X <- cbind(x, w); Z <- cbind(z, w)
# Dimensions
k <- ncol(X); kz <- ncol(Z)  
# Priors
b0 <- rep(0, k); B0i <- diag(1e-5, k)
g0 <- rep(0, kz); G0i <- diag(1e-5, kz)
nu <- 3; Psi0 <- nu * 1000 * diag(2); Psi0i <- solve(Psi0)
# MCMC parameters
mcmc <- 5000; burnin <- 1000
tot <- mcmc + burnin; thin <- 1
# Auxiliary elements
XtX <- t(X)%*%X; ZtZ <- t(Z)%*%Z; nun <- nu + length(y)
# Gibbs sampling
PostBeta <- function(Sigma, Gamma){
    w1 <- Sigma[1,1] - Sigma[1,2]^2/Sigma[2,2]
    Bn <- solve(w1^(-1)*XtX + B0i)
    yaux <- y - (Sigma[1,2]/Sigma[2,2])*(x - Z%*%Gamma)
    bn <- Bn%*%(B0i%*%b0 + w1^(-1)*t(X)%*%yaux)
    Beta <- MASS::mvrnorm(1, bn, Bn)
    return(Beta)
}
PostGamma <- function(Sigma, Beta){
    w2 <- Sigma[2,2] - Sigma[1,2]^2/Sigma[1,1]
    Gn <- solve(w2^(-1)*ZtZ + G0i)
    xaux <- x - (Sigma[1,2]/Sigma[1,1])*(y - X%*%Beta)
    gn <- Gn%*%(G0i%*%g0 + w2^(-1)*t(Z)%*%xaux)
    Gamma <- MASS::mvrnorm(1, gn, Gn)
    return(Gamma)
}
PostSigma <- function(Beta, Gamma){
    Uy <- y - X%*%Beta; Ux <- x - Z%*%Gamma
    U <- cbind(Uy, Ux)
    Psin <- solve(Psi0i + t(U)%*%U)
    Sigmai <- rWishart::rWishart(1, df = nun, Sigma = Psin)
    Sigma <- solve(Sigmai[,,1]) 
    return(Sigma)
}
PostBetas <- matrix(0, tot, k)
PostGammas <- matrix(0, tot, kz)
PostSigmas <- matrix(0, tot, 2*(2+1)/2)
Beta <- rep(0, k); Gamma <- rep(0, kz)
pb <- txtProgressBar(min = 0, max = tot, style = 3)

# ---- 13.4 Instrumental variables (IV)
for(s in 1:tot){
    Sigma <- PostSigma(Beta = Beta, Gamma = Gamma)
    Beta <- PostBeta(Sigma = Sigma, Gamma = Gamma)
    Gamma <- PostGamma(Sigma = Sigma, Beta = Beta)
    PostBetas[s,] <- Beta
    PostGammas[s,] <- Gamma
    PostSigmas[s,] <- matrixcalc::vech(Sigma)
    setTxtProgressBar(pb, s)
}

# ---- 13.4 Instrumental variables (IV)
close(pb)

# ---- 13.4 Instrumental variables (IV)
keep <- seq((burnin+1), tot, thin)
Bs <- PostBetas[keep,]
Gs <- PostGammas[keep,]
Sigmas <- PostSigmas[keep,]
summary(coda::mcmc(Bs))

# ---- 13.4 Instrumental variables (IV)
summary(coda::mcmc(Gs))

# ---- 13.4 Instrumental variables (IV)
summary(coda::mcmc(Sigmas))

# ---- 13.4 Instrumental variables (IV)
# Extract posterior draws for the treatment effect (participation = p401)
beta_draws <- Bs[,1]
# Plot posterior distribution of treatment effect
df_beta <- data.frame(effect = as.vector(beta_draws))
ggplot(df_beta, aes(x = effect)) + geom_density(fill = "steelblue", alpha = 0.6) +
geom_vline(xintercept = mean(beta_draws), color = "red", linetype = "dashed", linewidth = 1) + labs( title = "Posterior Distribution of 401(k) Participation Effect", x = expression(beta["p401"]), y = "Density") + theme_minimal(base_size = 14)
