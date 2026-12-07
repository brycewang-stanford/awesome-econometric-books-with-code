# ---- Listing 4.1/4.2: ES
p = c(0.5,0.1,0.05,0.025,0.01,0.001)
VaR = -qnorm(p)
ES = dnorm(qnorm(p))/p
cat("Probabilities:", paste0(p*100,"%"), "\n",
   "VaR:", VaR, "\n",
   "ES:", ES)
