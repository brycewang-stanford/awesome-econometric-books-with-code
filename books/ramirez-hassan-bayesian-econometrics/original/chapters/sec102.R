# ---- 10.2 The Gaussian linear model
rm(list = ls()); set.seed(010101)
N <- 1000
K1 <- 6; K2 <- 4; K <- K1 + K2
X1 <- matrix(rnorm(N*K1,1 ,1), N, K1)
X2 <- matrix(rbinom(N*K2, 1, 0.5), N, K2)
X <- cbind(X1, X2); e <- rnorm(N, 0, 0.5)
B <- c(1,0,0,0,0.5,0,0,0,0,-0.7)
y <- 1 + X%*%B + e
BMAglm <- BMA::bicreg(X, y, strict = FALSE, OR = 50) 
summary(BMAglm)

# ---- 10.2 The Gaussian linear model
BMAreg <- BMA::MC3.REG(y, X, num.its=500)

# ---- 10.2 The Gaussian linear model
Models <- unique(BMAreg[["variables"]])
nModels <- dim(Models)[1]
nVistModels <- dim(BMAreg[["variables"]])[1]
PMP <- NULL
for(m in 1:nModels){
    idModm <- NULL
    for(j in 1:nVistModels){
        if(sum(Models[m,] == BMAreg[["variables"]][j,]) == K){
            idModm <- c(idModm, j)
        }else{
            idModm <- idModm
        } 
    }
    PMPm <- sum(BMAreg[["post.prob"]][idModm])
    PMP <- c(PMP, PMPm)
}
PIP <- NULL
for(k in 1:K){
    PIPk <- sum(PMP[which(Models[,k] == 1)])
    PIP <- c(PIP, PIPk)
}
plot(PIP)

# ---- 10.2 The Gaussian linear model
Means <- matrix(0, nModels, K)
Vars <- matrix(0, nModels, K)
for(m in 1:nModels){
    idXs <- which(Models[m,] == 1)
    if(length(idXs) == 0){
        Regm <- lm(y ~ 1)
    }else{
        Xm <- X[, idXs]
        Regm <- lm(y ~ Xm)
        SumRegm <- summary(Regm)
        Means[m, idXs] <- SumRegm[["coefficients"]][-1,1]
        Vars[m, idXs] <- SumRegm[["coefficients"]][-1,2]^2 
    } 
}
BMAmeans <- colSums(Means*PMP)
BMAsd <- (colSums(PMP*Vars)  + colSums(PMP*(Means-matrix(rep(BMAmeans, each = nModels), nModels, K))^2))^0.5
BMAmeans

# ---- 10.2 The Gaussian linear model
BMAsd

# ---- 10.2 The Gaussian linear model
BMAmeans/BMAsd

# ---- 10.2 The Gaussian linear model
rm(list = ls()); set.seed(010101)
N <- 1000
K1 <- 6; K2 <- 4; K <- K1 + K2
X1 <- matrix(rnorm(N*K1,1 ,1), N, K1)
X2 <- matrix(rbinom(N*K2, 1, 0.5), N, K2)
X <- cbind(X1, X2); e <- rnorm(N, 0, 0.5)
B <- c(1,0,0,0,0.5,0,0,0,0,-0.7)
y <- 1 + X%*%B + e
LogMLfunt <- function(Model){
    indr <- Model == 1
    kr <- sum(indr)
    if(kr > 0){
        gr <- ifelse(N > kr^2, 1/N, kr^(-2))
        Xr <- matrix(Xnew[ , indr], ncol = kr)
        PX <- Xr%*%solve(t(Xr)%*%Xr)%*%t(Xr)
        s2pos <- c((t(y - mean(y))%*%(y - mean(y))) - t(y)%*%PX%*%y/(1 + gr))
        mllMod <- (kr/2)*log(gr/(1+gr))-(N-1)/2*log(s2pos)
    }else{
        gr <- ifelse(N > kr^2, 1/N, kr^(-2))
        s2pos <- c((t(y - mean(y))%*%(y - mean(y))))
        mllMod <- (kr/2)*log(gr/(1+gr))-(N-1)/2*log(s2pos)
    }
    return(mllMod)
}
combs <- expand.grid(c(0,1), c(0,1), c(0,1), c(0,1), c(0,1),c(0,1), c(0,1), c(0,1), c(0,1), c(0,1))
Xnew <- apply(X, 2, scale)
mll <- sapply(1:2^K, function(s){LogMLfunt(matrix(combs[s,], 1, K))})
MaxPMP <- which.max(mll); StMarLik <- exp(mll-max(mll))
PMP <- StMarLik/sum(StMarLik)
PMP[MaxPMP]

# ---- 10.2 The Gaussian linear model
combs[MaxPMP,]

# ---- 10.2 The Gaussian linear model
PIP <- NULL
for(k in 1:K){
    PIPk <- sum(PMP[which(combs[,k] == 1)]); PIP <- c(PIP, PIPk)
}
PIP

# ---- 10.2 The Gaussian linear model
nModels <- dim(combs)[1]; Means <- matrix(0, nModels, K)
Vars <- matrix(0, nModels, K)
for(m in 1:nModels){
    idXs <- which(combs[m,] == 1)
    if(length(idXs) == 0){
        Regm <- lm(y ~ 1)
    }else{
        Xm <- X[, idXs]; Regm <- lm(y ~ Xm)
        SumRegm <- summary(Regm)
        Means[m, idXs] <- SumRegm[["coefficients"]][-1,1]
        Vars[m, idXs] <- SumRegm[["coefficients"]][-1,2]^2 
    }
}
BMAmeans <- colSums(Means*PMP)
BMAmeans

# ---- 10.2 The Gaussian linear model
BMAsd <- (colSums(PMP*Vars)  + colSums(PMP*(Means-matrix(rep(BMAmeans, each = nModels), nModels, K))^2))^0.5
BMAsd

# ---- 10.2 The Gaussian linear model
BMAmeans/BMAsd

# ---- 10.2 The Gaussian linear model
#### MC3 Algorithm ####
M <- 100
Models <- matrix(rbinom(K*M, 1, p = 0.5), ncol=K, nrow = M)
mllnew <- sapply(1:M,function(s){LogMLfunt(matrix(Models[s,], 1, K))})
oind <- order(mllnew, decreasing = TRUE)
mllnew <- mllnew[oind]; Models <- Models[oind, ]; iter <- 1000
pb <- txtProgressBar(min = 0, max = iter, style = 3); s <- 1

# ---- 10.2 The Gaussian linear model
while(s <= iter){
    ActModel <- Models[M,]; idK <- which(ActModel == 1)
    Kact <- length(idK)
    if(Kact < K & Kact > 1){
        CardMol <- K; opt <- sample(1:3, 1)
        if(opt == 1){ # Same
            CandModel <- ActModel
        }else{
            if(opt == 2){ # Add
                All <- 1:K; NewX <- sample(All[-idK], 1)
                CandModel <- ActModel; CandModel[NewX] <- 1
            }else{ # Subtract
                LessX <- sample(idK, 1); CandModel <- ActModel
                CandModel[LessX] <- 0
            }
        }
    }else{
        CardMol <- K + 1
        if(Kact == K){
            opt <- sample(1:2, 1)
            if(opt == 1){ # Same
                CandModel <- ActModel
            }else{ # Subtract
                LessX <- sample(1:K, 1); CandModel <- ActModel
                CandModel[LessX] <- 0
            }
        }else{
            if(K == 1){
                opt <- sample(1:3, 1)
                if(opt == 1){ # Same
                    CandModel <- ActModel
                }else{
                    if(opt == 2){ # Add
                        All <- 1:K; NewX <- sample(All[-idK], 1)
                        CandModel <- ActModel; CandModel[NewX] <- 1
                    }else{ # Subtract
                        LessX <- sample(idK, 1); CandModel <- ActModel
                        CandModel[LessX] <- 0
                    }
                }
            }else{ # Add
                NewX <- sample(1:K, 1); CandModel <- ActModel
                CandModel[NewX] <- 1
            }
        }
    }
    LogMLact <- LogMLfunt(matrix(ActModel, 1, K))
    LogMLcand <- LogMLfunt(matrix(CandModel, 1, K))
    alpha <- min(1, exp(LogMLcand-LogMLact))
    u <- runif(1)
    if(u <= alpha){
        mllnew[M] <- LogMLcand; Models[M, ] <- CandModel
        oind <- order(mllnew, decreasing = TRUE)
        mllnew <- mllnew[oind]; Models <- Models[oind, ]
    }else{
        mllnew <- mllnew; Models <- Models
    }
    s <- s + 1
    setTxtProgressBar(pb, s)
}

# ---- 10.2 The Gaussian linear model
close(pb)

# ---- 10.2 The Gaussian linear model
ModelsUni <- unique(Models)
mllnewUni <- sapply(1:dim(ModelsUni)[1], function(s){LogMLfunt(matrix(ModelsUni[s,], 1, K))})
StMarLik <- exp(mllnewUni-mllnewUni[1])
PMP <- StMarLik/sum(StMarLik) # PMP based on unique selected models
nModels <- dim(ModelsUni)[1]
StMarLik <- exp(mllnew-mllnew[1])
PMPold <- StMarLik/sum(StMarLik) # PMP all selected models
PMPot <- NULL
PMPap <- NULL
FreqMod <- NULL
for(m in 1:nModels){
    idModm <- NULL
    for(j in 1:M){
        if(sum(ModelsUni[m,] == Models[j,]) == K){
            idModm <- c(idModm, j)
        }else{
            idModm <- idModm
        }
    }
    PMPm <- sum(PMPold[idModm]) # PMP unique models using sum of all selected models
    PMPot <- c(PMPot, PMPm)
    PMPapm <- length(idModm)/M # PMP using relative frequency in all selected models
    PMPap <- c(PMPap, PMPapm)
    FreqMod <- c(FreqMod, length(idModm))
}
PIP <- NULL
for(k in 1:K){
    PIPk <- sum(PMP[which(ModelsUni[,k] == 1)])
    PIP <- c(PIP, PIPk)
}
Means <- matrix(0, nModels, K)
Vars <- matrix(0, nModels, K)
for(m in 1:nModels){
    idXs <- which(ModelsUni[m,] == 1)
    if(length(idXs) == 0){
        Regm <- lm(y ~ 1)
    }else{
        Xm <- X[, idXs]
        Regm <- lm(y ~ Xm)
        SumRegm <- summary(Regm)
        Means[m, idXs] <- SumRegm[["coefficients"]][-1,1]
        Vars[m, idXs] <- SumRegm[["coefficients"]][-1,2]^2 
    }
}
BMAmeans <- colSums(Means*PMP)
BMAsd <- (colSums(PMP*Vars)  + colSums(PMP*(Means-matrix(rep(BMAmeans, each = nModels), nModels, K))^2))^0.5 
BMAmeans; BMAsd; BMAmeans/BMAsd

# ---- 10.2 The Gaussian linear model
rm(list = ls())
set.seed(010101)
simIV <- function(delta1,delta2,beta0,betas1,betas2,beta2,Sigma,n,z) {
    eps <- matrix(rnorm(3*n),ncol=3) %*% chol(Sigma)
    xs1 <- z%*%delta1 + eps[,1]
    xs2 <- z%*%delta2 + eps[,2]
    x2 <- rnorm(dim(z)[1])
    y <- beta0+betas1*xs1+betas2*xs2+beta2*x2 + eps[,3]
    X <- as.matrix(cbind(xs1,xs2,1,x2)) 
    colnames(X) <- c("x1en","x2en","cte","xex")
    y <- matrix(y,dim(z)[1],1)
    colnames(y) <- c("y")
    list(X=X,y=y)
}
n <- 1000 ; p <- 3 
z <- matrix(runif(n*p),ncol=p)
rho31 <- 0.8; rho32 <- 0.5;
Sigma <- matrix(c(1,0,rho31,0,1,rho32,rho31,rho32,1),ncol=3)
delta1 <- c(4,-1,2); delta2 <- c(-2,3,-1); betas1 <- .5; betas2 <- -1; beta2 <- 1; beta0 <- 2
simiv <- simIV(delta1,delta2,beta0,betas1,betas2,beta2,Sigma,n,z)
nW <- 18
W <- matrix(rnorm(nW*dim(z)[1]),dim(z)[1],nW)
YXW<-cbind(simiv$y, simiv$X, W)
y <- YXW[,1]; X <- YXW[,2:3]; W <- YXW[,-c(1:3)]
S <- 10000; burnin <- 1000
regivBMA <- ivbma::ivbma(Y = y, X = X, Z = z, W = W, s = S+burnin, b = burnin, odens = S, print.every = round(S/10), run.diagnostics = FALSE)

# ---- 10.2 The Gaussian linear model
PIPmain <- regivBMA[["L.bar"]] # PIP outcome
PIPmain

# ---- 10.2 The Gaussian linear model
EVmain <- regivBMA[["rho.bar"]] # Posterior mean outcome
EVmain

# ---- 10.2 The Gaussian linear model
PIPaux <- regivBMA[["M.bar"]] # PIP auxiliary
EVaux <- regivBMA[["lambda.bar"]] # Posterior mean auxiliary
plot(EVaux[,1])

# ---- 10.2 The Gaussian linear model
plot(EVaux[,2])

# ---- 10.2 The Gaussian linear model
EVsigma <- regivBMA[["Sigma.bar"]] # Posterior mean variance matrix
EVsigma

# ---- 10.2 The Gaussian linear model
rm(list = ls()); set.seed(010101)
T <- 500; K <- 3
X <- matrix(rnorm(T*K, mean = 0.5, sd = 0.8), T, K)
combs <- expand.grid(c(0,1), c(0,1), c(0,1))
B1 <- 0.5; B2t <- seq(1, 2, length.out=T )
a <- 0.75; B3t <- c(rep(-1,round(a*T)), rep(0,round((1-a)*T)))
B4 <- 1.2; sigma <- 1; mu <- rnorm(T, 0, sigma)
y <- B1 + X[,1]*B2t + X[,2]*B3t + X[,3]*B4 + mu
T0 <- 50
dma.test <- dma::dma(X, y, combs, lambda=.99, gamma=.99, initialperiod = T0)
plot(dma.test[["pmp"]][-c(1:T0),8], type = "l", col = "green", main = "Posterior model probability", xlab = "Time", ylab = "PMP")
lines(dma.test[["pmp"]][-c(1:T0),6], col = "red")
legend(x = 0, y = 1, legend = c("Model: All regressors", "Model: Regressors 2 and 4"), col = c("green", "red"), lty=1:1, cex=0.8)

# ---- 10.2 The Gaussian linear model
require(latex2exp)
plot(dma.test[["thetahat.ma"]][-c(1:T0),1], type = "l", col = "green", main = "Bayesian model average filtering recursion", xlab = "Time", ylab = TeX("$\\beta_{1}$"))
abline(h = B1, col = "red")
legend(x = 0, y = 0.4, legend = c("State filtering", "State population"), col = c("green", "red"), lty=1:1, cex=0.8)

# ---- 10.2 The Gaussian linear model
plot(dma.test[["thetahat.ma"]][-c(1:T0),2], type = "l", col = "green", main = "Bayesian model average filtering recursion", xlab = "Time", ylab = TeX("$\\beta_{2t}$"), ylim = c(0.5,2))
lines(B2t[-c(1:T0)], col = "red")
legend(x = 0, y = 0.8, legend = c("State filtering", "State population"), col = c("green", "red"), lty=1:1, cex=0.8)

# ---- 10.2 The Gaussian linear model
plot(dma.test[["thetahat.ma"]][-c(1:T0),3], type = "l", col = "green", main = "Bayesian model average filtering recursion", xlab = "Time", ylab = TeX("$\\beta_{3t}$"))
lines(B3t[-c(1:T0)], col = "red")
legend(x = 0, y = -0.4, legend = c("State filtering", "State population"), col = c("green", "red"), lty=1:1, cex=0.8)

# ---- 10.2 The Gaussian linear model
plot(dma.test[["thetahat.ma"]][-c(1:T0),4], type = "l", col = "green", main = "Bayesian model average filtering recursion", xlab = "Time", ylab = TeX("$\\beta_{4t}$"))
abline(h = B4, col = "red")
legend(x = 0, y = 1.3, legend = c("State filtering", "State population"), col = c("green", "red"), lty=1:1, cex=0.8)
