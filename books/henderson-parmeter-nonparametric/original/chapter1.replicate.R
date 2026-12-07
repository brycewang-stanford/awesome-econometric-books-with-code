## Code to replicate the examples in Chapter 1 - Replicate
## There is no separate procedure code for this file (it calls from Chapters 2, 5 and 6)

	rm(list=ls())
	set.seed(123456)

	## Libraries
	library(stats)		
	library(memisc)
	library(minqa)
	library(graphics)
	library(micEconCES)

	## Kernel choice (epanechnikov, biweight, triweight, gaussian)
	kernel = "gaussian"

	## Calling the source code for Chapters 2, 5 and 6
	source("sourcecode/chapter2.code.R")
	source("sourcecode/chapter5.code.R")
	source("sourcecode/chapter6.code.R")

	##################################################################
	## CO2 Emissions
	##################################################################

	dat <- read.csv("data/co2.emissions.csv", header=TRUE)
	attach(dat)

	pcemission.1960 <- sort(as.matrix(pcemission.1960))
	pcemission.2005 <- sort(as.matrix(pcemission.2005))

	n <- length(pcemission.1960)

	bw.1960 <- 1.06*sd(pcemission.1960)*n^(-.2)
	bw.2005 <- 1.06*sd(pcemission.2005)*n^(-.2)

	f.1960 <- kdensity(pcemission.1960,bw.1960)$est.den
	f.2005 <- kdensity(pcemission.2005,bw.2005)$est.den

	plot(pcemission.1960,f.1960,type="l",xlim=c(0,6),ylim=c(0,0.4),
		xlab="per capita emissions",ylab="density",lwd=2,lty=1)
	lines(pcemission.2005,f.2005,type="l",lwd=2,lty=2)
	legend(4.5,0.375,legend=c("1960","2005"),
		lty=c(1,2),
		lwd=rep(2,2),
		col=c("black","black"))

	dev.new()

	##################################################################
	## Ullah 1985
	##################################################################

	library(SemiPar)
	data(age.income)
	attach(age.income)
	age <- as.matrix(age)
	age.square <- as.matrix(age^2)
	log.income <- as.matrix(log.income)

	n <- length(age)
	q <- 1

	## Rule of Thumb for Initial bandwidths (normal reference)
	## Note that there is no theoretical foundation for the regression case
	bw.ullah <- 1.06*apply(age,2,sd)*(n^(-1/5))

	## Estimation 
	thetahat <- lcls(y=log.income,x=age,bw.ullah)
	para.fit <- lm(log.income~age+age.square)$fit

	## Figure
	plot(age,thetahat[,1],type="l",xlim=c(20,65),ylim=c(12.5,14),
		xlab="age",ylab="log(income)",lwd=2)
	lines(age,para.fit,type="l",lwd=2,lty=2)
	points(age,log.income,cex=0.7)

	dev.new()

	#############################################################
	## Anglin and Gencay (1996)
	#############################################################

	dat <- read.csv("data/anglin.gencay.1996.csv", header=TRUE)
	attach(dat)
	dat <- dat[order(dat[,2]),]
	sell <- log(dat[,1])
	lot <- log(dat[,2])
	sell <- as.matrix(sell)
	lot <- as.matrix(lot)

	n <- length(sell)
	q <- 1

	## Rule of Thumb for Initial bandwidths (normal reference)
	## Note that there is no theoretical foundation for the regression case
	bw.ag <- 1.06*apply(lot,2,sd)*(n^(-1/5))

	## Finding the minimum for the lscv function
	lower <- rep(0,1)
	upper <- 5*apply(lot,2,sd)
	bw.optim <- bobyqa(bw.ag,llls.lscv, lower, upper, control = list(npt = 4*n), y=sell, x=lot)
 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.ag <- bw.optim$par

	## Estimation 
	thetahat <- llls(y=sell,x=lot,bw.ag)

	## Initial figure 
	plot(lot,thetahat[,1],type="l",
		xlab="log(lot size)",ylab="log(price)",lwd=2)
	points(lot,sell,cex=0.7)

	## Boostrap standard errors
	B.se <- 399
	resid <- sell-thetahat[,1]
	boot.no <- matrix(0,n,B.se)

	for (jj in 1:B.se){

    		## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)
    		y.new <- thetahat[,1]+resid.star
		thetahat.star <- llls(y.new,lot,bw.ag)
		boot.no[,jj] <- thetahat.star[,1]

	}

	## Calculate standard errors and generic bounds (plus or minus two)
  	fit.se <- sapply(1:n,function(i){sd(boot.no[i,])})  
	upper <- thetahat[,1] + 2*fit.se
	lower <- thetahat[,1] - 2*fit.se

	plot(lot,thetahat[,1],type="l",
		xlab="log(lot size)",ylab="log(price)",lwd=2)
	lines(lot,upper,type="l",lwd=2,lty=2)
	lines(lot,lower,type="l",lwd=2,lty=2)
	points(lot,sell,cex=0.7)



