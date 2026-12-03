# ---- Chapter 16 Qualitative and LDV Models
rm(list=ls()) #Removes all items in Environment!
library(nlWaldTest) # for the `nlWaldtest()` function
library(lmtest) #for `coeftest()` and `bptest()`.
library(broom) #for `glance(`) and `tidy()`
library(PoEdata) #for PoE4 datasets
library(car) #for `hccm()` robust standard errors
library(sandwich)
library(knitr) #for `kable()`
library(forecast) 
library(AER)
library(xtable)

# ---- 16.2 The Probit Model
x <- seq(-3,3, .2)
plot(x, pnorm(x), type="l", xlab="b1+b2x", ylab="P[y=1]")
plot(x, dnorm(x), type="l")

# ---- 16.3 The Transportation Example
data("transport", package="PoEdata")
auto.probit <- glm(auto~dtime, family=binomial(link="probit"), 
                   data=transport)
kable(tidy(auto.probit), digits=4, align='c', caption=
        "Transport example, estimated by probit")

# ---- 16.3 The Transportation Example
xdtime <- data.frame(dtime=2)
predLinear <- predict(auto.probit, xdtime, 
                data=transport, type="link")
DpDdtime <- coef(auto.probit)[[2]]*dnorm(predLinear)
DpDdtime

# ---- 16.3 The Transportation Example
xdtime <- data.frame(dtime=3)
predProbit <- predict(auto.probit, xdtime, 
              data=transport, type="response")
predProbit

# ---- 16.3 The Transportation Example
avgPredLinear <- predict(auto.probit, type="link")
avgPred <- mean(dnorm(avgPredLinear))
AME <- avgPred*coef(auto.probit)
AME

# ---- 16.4 The Logit Model for Binary Choice
data("coke", package="PoEdata")
coke.logit <- glm(coke~pratio+disp_coke+disp_pepsi, 
              data=coke, family=binomial(link="logit"))
kable(tidy(coke.logit), digits=5, align="c",
      caption="Logit estimates for the 'coke' dataset")

# ---- 16.4 The Logit Model for Binary Choice
coke.LPM <- lm(coke~pratio+disp_coke+disp_pepsi, 
              data=coke)
coke.probit <- glm(coke~pratio+disp_coke+disp_pepsi, 
              data=coke, family=binomial(link="probit"))
stargazer(coke.LPM, coke.probit, coke.logit,
  header=FALSE, 
  title="Three binary choice models for the 'coke' dataset",
  type=.stargazertype,
  keep.stat="n",digits=4, single.row=FALSE,
  intercept.bottom=FALSE,
  model.names=FALSE,
  column.labels=c("LPM","probit","logit"))

# ---- 16.4 The Logit Model for Binary Choice
tble <- data.frame(table(true=coke$coke, 
              predicted=round(fitted(coke.logit))))
kable(tble, align='c', caption="Logit prediction results")

# ---- 16.4 The Logit Model for Binary Choice
Hnull <- "disp_coke+disp_pepsi=0"
linearHypothesis(coke.logit, Hnull)

# ---- 16.4 The Logit Model for Binary Choice
Hnull <- c("disp_coke=0", "disp_pepsi=0")
linearHypothesis(coke.logit, Hnull)

# ---- 16.5 Multinomial Logit
library(nnet)
data("nels_small", package="PoEdata")
nels.multinom <- multinom(psechoice~grades, data=nels_small)

# ---- 16.5 Multinomial Logit
summary(nels.multinom)

# ---- 16.5 Multinomial Logit
medGrades <- median(nels_small$grades)
fifthPercentileGrades <- quantile(nels_small$grades, .05)
newdat <- data.frame(grades=c(medGrades, fifthPercentileGrades))
pred <- predict(nels.multinom, newdat, "probs")
pred

# ---- 16.6 The Conditional Logit Model
library(MCMCpack)
data("cola", package="PoEdata")
N <- nrow(cola)
N3 <- N/3
price1 <- cola$price[seq(1,N,by=3)]
price2 <- cola$price[seq(2,N,by=3)]
price3 <- cola$price[seq(3,N,by=3)]

bchoice <- rep("1", N3)
for (j in 1:N3){
    if(cola$choice[3*j-1]==1) bchoice[j] <- "2"
    if(cola$choice[3*j]==1) bchoice[j] <- "3"
 }
cola.clogit <- MCMCmnl(bchoice ~
    choicevar(price1, "b2", "1")+
    choicevar(price2, "b2", "2")+
    choicevar(price3, "b2", "3"),
    baseline="3", mcmc.method="IndMH")

# ---- 16.6 The Conditional Logit Model
sclogit <- summary(cola.clogit)
tabMCMC <- as.data.frame(sclogit$statistics)[,1:2]
row.names(tabMCMC)<- c("b2","b11","b12")
kable(tabMCMC, digits=4, align="c",
caption="Conditional logit estimates for the 'cola' problem")

# ---- 16.6 The Conditional Logit Model
pPepsi <- 1
pSevenup <- 1.25
pCoke <- 1.10
b13 <- 0
b2  <- tabMCMC$Mean[1]
b11 <- tabMCMC$Mean[2]
b12 <- tabMCMC$Mean[3]

# The probability that individual i chooses Pepsi:
PiPepsi <- exp(b11+b2*pPepsi)/
          (exp(b11+b2*pPepsi)+exp(b12+b2*pSevenup)+
                              exp(b13+b2*pCoke))
# The probability that individual i chooses Sevenup:
PiSevenup <- exp(b12+b2*pSevenup)/
          (exp(b11+b2*pPepsi)+exp(b12+b2*pSevenup)+
                              exp(b13+b2*pCoke))
# The probability that individual i chooses Coke:
PiCoke <- 1-PiPepsi-PiSevenup

# ---- 16.7 Ordered Choice Models
library(MCMCpack)
nels.oprobit <- MCMCoprobit(psechoice ~ grades, 
                data=nels_small, mcmc=10000)
sOprobit <- summary(nels.oprobit)
tabOprobit <- sOprobit$statistics[, 1:2]
kable(tabOprobit, digits=4, align="c",
caption="Ordered probit estimates for the 'nels' problem")

# ---- 16.7 Ordered Choice Models
mu1 <- -tabOprobit[1]
b <- tabOprobit[2]
mu2 <- tabOprobit[3]-tabOprobit[1]
xGrade <- c(mean(nels_small$grades), 
            quantile(nels_small$grades, 0.05))

# Probabilities:
prob1 <- pnorm(mu1-b*xGrade)
prob2 <- pnorm(mu2-b*xGrade)-pnorm(mu1-b*xGrade)
prob3 <- 1-pnorm(mu2-b*xGrade)

# Marginal effects:
Dp1DGrades <- -pnorm(mu1-b*xGrade)*b
Dp2DGrades <- (pnorm(mu1-b*xGrade)-pnorm(mu2-b*xGrade))*b
Dp3DGrades <- pnorm(mu2-b*xGrade)*b

# ---- 16.8 Models for Count Data
data("olympics", package="PoEdata")
olympics.count <- glm(medaltot~log(pop)+log(gdp), 
                  family= "poisson", 
                  na.action=na.omit,
                  data=olympics)
kable(tidy(olympics.count), digits=4, align='c',
caption="Poisson model for the 'olympics' problem")

# ---- 16.8 Models for Count Data
library(AER)
dispersiontest(olympics.count)

# ---- 16.9 The Tobit, or Censored Data Model
data("mroz", package="PoEdata")
hist(mroz$hours, breaks=20, col="grey")

# ---- 16.9 The Tobit, or Censored Data Model
library(AER)
mroz.tobit <- tobit(hours~educ+exper+age+kidsl6, 
                    data=mroz)
sMrozTobit <- summary(mroz.tobit)
sMrozTobit

# ---- 16.9 The Tobit, or Censored Data Model
xEduc <- 12.29
xExper <- 10.63
xAge <- 42.54
xKids <- 1
bInt <- coef(mroz.tobit)[[1]]
bEduc <- coef(mroz.tobit)[[2]]
bExper <- coef(mroz.tobit)[[3]]
bAge <- coef(mroz.tobit)[[4]]
bKids <- coef(mroz.tobit)[[5]]
bSigma <- mroz.tobit$scale
Phactor <- pnorm((bInt+bEduc*xEduc+bExper*xExper+
            bAge*xAge+bKids*xKids)/bSigma)
DhoursDeduc <- bEduc*Phactor

# ---- 16.10 The Heckit, or Sample Selection Model
library(sampleSelection)
wage.heckit <- selection(lfp~age+educ+I(kids618+kidsl6)+mtr,
                         log(wage)~educ+exper, 
                         data=mroz, method="ml")
summary(wage.heckit)
