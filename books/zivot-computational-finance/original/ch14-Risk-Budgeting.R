# ---- 14 Portfolio Risk Budgeting
suppressPackageStartupMessages(library(corrplot))
suppressPackageStartupMessages(library(IntroCompFinR))
suppressPackageStartupMessages(library(PerformanceAnalytics))
options(digits=3)

# ---- 14.3 Portfolio risk reports
# asset information
asset.names <- c("MSFT", "NORD", "SBUX") 
mu.vec = c(0.0427, 0.0015, 0.0285) 
sigma.mat = matrix(c(0.0100, 0.0018, 0.0011,                      
                     0.0018, 0.0109, 0.0026,                      
                     0.0011, 0.0026, 0.0199),                    
                   nrow=3, ncol=3) 
sig.vec = sqrt(diag(sigma.mat))
names(mu.vec) = names(sig.vec) = asset.names 
dimnames(sigma.mat) = list(asset.names, asset.names)
# equally weighted portfolio information
W0 = 100000
x = rep(1/3, 3) 
d = x*W0
names(x) = asset.names 
mu.px = as.numeric(crossprod(x, mu.vec)) 
sig.px = as.numeric(sqrt(t(x)%*%sigma.mat%*%x))

# ---- 14.3 Portfolio risk reports
MCR.vol.x = (sigma.mat%*%x)/sig.px 
CR.vol.x = x*MCR.vol.x 
PCR.vol.x = CR.vol.x/sig.px

# ---- 14.3 Portfolio risk reports
riskReportVol.px = cbind(d, x, sig.vec, MCR.vol.x, 
                         CR.vol.x, PCR.vol.x) 
PORT = c(W0, 1, NA, NA, sum(CR.vol.x), sum(PCR.vol.x)) 
riskReportVol.px = rbind(riskReportVol.px, PORT) 
colnames(riskReportVol.px) = c("Dollar", "Weight", "Vol", 
                               "MCR", "CR", "PCR") 
riskReportVol.px

# ---- 14.3 Portfolio risk reports
delta.vol.px = (MCR.vol.x["MSFT",] - MCR.vol.x["SBUX",])*0.1 
delta.vol.px

# ---- 14.3 Portfolio risk reports
sig.px + delta.vol.px

# ---- 14.3 Portfolio risk reports
x1 = x + c(0.1, 0, -0.1) 
sig.px1 = as.numeric(sqrt(t(x1)%*%sigma.mat%*%x1)) 
sig.px1

# ---- 14.3 Portfolio risk reports
sig.px1 - sig.px

# ---- 14.3 Portfolio risk reports
# portfolio 5% normal VaR
alpha = 0.05 
# risk budget calculations
VaR.px = abs(W0*(mu.px + sig.px*qnorm(alpha))) 
MCR.VaR.x = abs(W0*(mu.vec + MCR.vol.x*qnorm(alpha))) 
CR.VaR.x = x*MCR.VaR.x 
PCR.VaR.x = CR.VaR.x/VaR.px
# risk report
VaR.vec = abs(W0*(mu.vec + sig.vec*qnorm(alpha))) 
riskReportVaR.px = cbind(d, x, VaR.vec, MCR.VaR.x, 
                         CR.VaR.x, PCR.VaR.x) 
PORT = c(W0, 1, NA, NA, sum(CR.VaR.x), sum(PCR.VaR.x)) 
riskReportVaR.px = rbind(riskReportVaR.px, PORT) 
colnames(riskReportVaR.px) = c("Dollar", "Weight", "VaR", 
                               "MCR", "CR", "PCR") 
riskReportVaR.px

# ---- 14.3 Portfolio risk reports
delta.VaR.px = (MCR.VaR.x["MSFT",] - MCR.VaR.x["SBUX",])*0.1 
delta.VaR.px

# ---- 14.3 Portfolio risk reports
VaR.px + delta.VaR.px

# ---- 14.3 Portfolio risk reports
mu.px1 = as.numeric(crossprod(x1, mu.vec)) 
VaR.px1 = abs(W0*(mu.px1 + sig.px1*qnorm(alpha))) 
VaR.px1 - VaR.px

# ---- 14.3 Portfolio risk reports
VaR.px1

# ---- 14.4.1 \(\sigma-\rho\) decomposition for \(\mathrm{MCR}_{i}^{\sigma}\)
rho.x = MCR.vol.x/sig.vec 
rho.x

# ---- 14.4.2 \(\sigma-\beta\) decomposition for \(\mathrm{MCR}_{i}^{\sigma}\)
beta.x = MCR.vol.x/sig.px 
beta.x
