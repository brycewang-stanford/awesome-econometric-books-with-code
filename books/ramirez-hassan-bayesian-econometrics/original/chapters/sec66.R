# ---- 6.6 Ordered probit model
rm(list = ls())
set.seed(010101)
Data <- read.csv("https://raw.githubusercontent.com/besmarter/BSTApp/refs/heads/master/DataApp/2HealthMed.csv", sep = ",", header = TRUE, quote = "")
attach(Data)

# ---- 6.6 Ordered probit model
y <- MedVisPrevOr 
# MedVisPrevOr: Ordered variable for preventive visits to doctors in one year: 1 (none), 2 (once), ... 6 (five or more)
X <- cbind(SHI, Female, Age, Age2, Est2, Est3, Fair, Good, Excellent, PriEd, HighEd, VocEd, UnivEd)
k <- dim(X)[2]
L <- length(table(y))
# Hyperparameters
b0 <- rep(0, k); c0 <- 1000; B0 <- c0*diag(k)
gamma0 <- rep(0, L-2); Gamma0 <- diag(L-2)
# MCMC parameters
mcmc <- 60000+1; thin <- 5; tuningPar <- 1/(L-2)^0.5
DataApp <- list(y = y, X = X, k = L)
Prior <- list(betabar = b0, A = solve(B0), dstarbar = gamma0, Ad = Gamma0)
mcmcpar <- list(R = mcmc, keep = 5, s = tuningPar, nprint = 0)
PostBeta <- bayesm::rordprobitGibbs(Data = DataApp, Prior = Prior, Mcmc = mcmcpar)

# ---- 6.6 Ordered probit model
BetasPost <- coda::mcmc(PostBeta[["betadraw"]])
colnames(BetasPost) <- c("SHI", "Female", "Age", "Age2", "Est2", "Est3", "Fair", "Good", "Excellent", "PriEd", "HighEd", "VocEd", "UnivEd")
summary(BetasPost)

# ---- 6.6 Ordered probit model
# Convergence diagnostics
coda::geweke.diag(BetasPost)

# ---- 6.6 Ordered probit model
coda::raftery.diag(BetasPost,q=0.5,r=0.05,s = 0.95)

# ---- 6.6 Ordered probit model
coda::heidel.diag(BetasPost)

# ---- 6.6 Ordered probit model
# Cut offs
Cutoffs <- PostBeta[["cutdraw"]]
summary(Cutoffs)

# ---- 6.6 Ordered probit model
coda::geweke.diag(Cutoffs)

# ---- 6.6 Ordered probit model
coda::heidel.diag(Cutoffs)

# ---- 6.6 Ordered probit model
coda::raftery.diag(Cutoffs[,-1],q=0.5,r=0.05,s = 0.95)
