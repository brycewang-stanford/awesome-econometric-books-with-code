# ---- 9.3 Poisson model
rm(list = ls()); set.seed(010101)
NT <- 1000; N <- 50
id <- c(1:N, sample(1:N, NT - N,replace=TRUE))
x1 <- rnorm(NT); x2 <- rnorm(NT); x3 <- rnorm(NT) 
X <- cbind(1, x1, x2, x3)
K1 <- dim(X)[2]; w1 <- rnorm(NT) 
W <- cbind(1, w1); K2 <- dim(W)[2]
B <- c(0.5, 0.4, 0.6, -0.6)
D <- c(0.7, 0.6); sig2 <- 0.1
b1 <- rnorm(N, 0, sd = D[1]^0.5)
b2 <- rnorm(N, 0, sd = D[2]^0.5)
b <- cbind(b1, b2)
yl <- NULL
for(i in 1:NT){
    ylmeani <- X[i,]%*%B + W[i,]%*%b[id[i],]
    yli <- rnorm(1, ylmeani, sig2^0.5)
    yl <- c(yl, yli)
}
lambdait <- exp(yl); y <- rpois(NT, lambdait)
Data <- as.data.frame(cbind(y, x1, x2, x3, w1, id))
mcmc <- 15000; burnin <- 5000; thin <- 10; tot <- mcmc + burnin
b0 <- rep(0, K1); B0 <- diag(K1); B0i <- solve(B0) 
r0 <- K2; R0 <- diag(K2); a0 <- 0.001; d0 <- 0.001
LatentMHV1 <- function(tuning, Beta, bs, sig2){
    ylhat <- rep(0, NT)
    accept <- NULL
    for(i in 1:NT){
        ids <- which(id == i)
        yi <- y[i]
        ylhatmeani <- X[i,]%*%Beta + W[i,]%*%bs[id[i],]
        ylhati <- rnorm(1, ylhatmeani, sd = sig2^0.5)
        lambdahati <- exp(ylhati)
        ei <- rnorm(1, 0, sd = tuning)
        ylpropi <- ylhati + ei
        lambdapropi <- exp(ylpropi)
        logPosthati <- sum(dpois(yi, lambdahati, log = TRUE) + dnorm(ylhati, ylhatmeani, sig2^0.5, log = TRUE))
        logPostpropi <- sum(dpois(yi, lambdapropi, log = TRUE) + dnorm(ylpropi, ylhatmeani, sig2^0.5, log = TRUE))
        alphai <- min(1, exp(logPostpropi - logPosthati))
        ui <- runif(1)
        if(ui <= alphai){
            ylhati <- ylpropi; accepti <- 1
        }else{
            ylhati <- ylhati; accepti <- 0
        }
        ylhat[i] <- ylhati
        accept <- c(accept, accepti)
    }
    res <- list(ylhat = ylhat, accept = mean(accept))
    return(res)
}
PostBeta <- function(D, ylhat, sig2){
    XVX <- matrix(0, K1, K1); XVy <- matrix(0, K1, 1)
    for(i in 1:N){
        ids <- which(id == i); Ti <- length(ids)
        Wi <- W[ids, ]
        Vi <- diag(Ti)*sig2 + Wi%*%D%*%t(Wi)
        ViInv <- solve(Vi); Xi <- X[ids, ]
        XVXi <- t(Xi)%*%ViInv%*%Xi
        XVX <- XVX + XVXi
        yi <- ylhat[ids]
        XVyi <- t(Xi)%*%ViInv%*%yi
        XVy <- XVy + XVyi
    }
    Bn <- solve(B0i + XVX); bn <- Bn%*%(B0i%*%b0 + XVy)
    Beta <- MASS::mvrnorm(1, bn, Bn)
    return(Beta)
}
Postb <- function(Beta, D, ylhat, sig2){
    Di <- solve(D); bis <- matrix(0, N, K2)
    for(i in 1:N){
        ids <- which(id == i)
        Wi <- W[ids, ]; Xi <- X[ids, ]
        yi <- ylhat[ids]
        Wtei <- sig2^(-1)*t(Wi)%*%(yi - Xi%*%Beta)
        Bni <- solve(sig2^(-1)*t(Wi)%*%Wi + Di)
        bni <- Bni%*%Wtei
        bi <- MASS::mvrnorm(1, bni, Bni)
        bis[i, ] <- bi
    }
    return(bis)
}
PostD <- function(bs){
    rn <- r0 + N; btb <- matrix(0, K2, K2)
    for(i in 1:N){
        bsi <- bs[i, ]; btbi <- bsi%*%t(bsi)
        btb <- btb + btbi
    }
    Rn <- d0*R0 + btb
    Sigma <- MCMCpack::riwish(v = rn, S = Rn)
    return(Sigma)
}
PostSig2 <- function(Beta, bs, ylhat){
    an <- a0 + 0.5*NT; ete <- 0
    for(i in 1:N){
        ids <- which(id == i)
        Xi <- X[ids, ]
        yi <- ylhat[ids]
        Wi <- W[ids, ]
        ei <- yi - Xi%*%Beta - Wi%*%bs[i, ]
        etei <- t(ei)%*%ei
        ete <- ete + etei
    }
    dn <- d0 + 0.5*ete 
    sig2 <- MCMCpack::rinvgamma(1, shape = an, scale = dn)
    return(sig2)
}
PostBetas <- matrix(0, tot, K1); PostDs <- matrix(0, tot, K2*(K2+1)/2)
Postbs <- array(0, c(N, K2, tot)); PostSig2s <- rep(0, tot)
Accepts <- rep(NULL, tot)
RegPois <- glm(y ~ X - 1, family = poisson(link = "log"))
SumPois <- summary(RegPois)
Beta <- SumPois[["coefficients"]][,1]
sig2 <- sum(SumPois[["deviance.resid"]]^2)/SumPois[["df.residual"]]
D <- diag(K2); bs1 <- rnorm(N, 0, sd = D[1,1]^0.5)
bs2 <- rnorm(N, 0, sd = D[2,2]^0.5); bs <- cbind(bs1, bs2)
tuning <- 0.1; ropt <- 0.44
tunepariter <- seq(round(tot/10, 0), tot, round(tot/10, 0));   l <- 1
pb <- txtProgressBar(min = 0, max = tot, style = 3)

# ---- 9.3 Poisson model
for(s in 1:tot){
    LatY <- LatentMHV1(tuning = tuning, Beta = Beta, bs = bs, sig2 = sig2)
    ylhat <- LatY[["ylhat"]]
    bs <- Postb(Beta = Beta, D = D, ylhat=ylhat, sig2 = sig2)
    D <- PostD(bs = bs)
    Beta <- PostBeta(D = D, ylhat = ylhat, sig2 = sig2)
    sig2 <- PostSig2(Beta = Beta, bs = bs, ylhat = ylhat)
    PostBetas[s,] <- Beta
    PostDs[s,] <- matrixcalc::vech(D)
    Postbs[, , s] <- bs; PostSig2s[s] <- sig2
    AcceptRate <- LatY[["accept"]]
    Accepts[s] <- AcceptRate
    if(AcceptRate > ropt){
        tuning = tuning*(2-(1-AcceptRate)/(1-ropt))
    }else{
        tuning = tuning/(2-AcceptRate/ropt)
    }
    if(s == tunepariter[l]){
        print(AcceptRate); l <- l + 1
    }
    setTxtProgressBar(pb, s)
}

# ---- 9.3 Poisson model
close(pb)

# ---- 9.3 Poisson model
keep <- seq((burnin+1), tot, thin)
Bs <- PostBetas[keep,]; Ds <- PostDs[keep,]
bs <- Postbs[, , keep]; sig2s <- PostSig2s[keep]
summary(coda::mcmc(Bs))

# ---- 9.3 Poisson model
summary(coda::mcmc(Ds))
