## Code to replicate the examples in Chapter 9 - Semiparametric regression
## See the relevant source code in the file "chapter9.code.R"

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

	## Calling the source
  	source("sourcecode/chapter2.code.R") ## density
	source("sourcecode/chapter5.code.R") ## regression
	source("sourcecode/chapter9.code.R") ## semiparametric

	## Data
	dat <- read.csv("data/hp.data.csv", header=TRUE)
   	dat <- subset(dat, complete.cases(dat))
  	attach(dat)
  
  	y <- y/mean(y)
  	k <- k/mean(k)
  	h <- h/mean(h)

	x <- cbind(k,h)
	x.name <- dimnames(x)[[2]]
	time.trend <- as.matrix(year - 1949)
	z <- time.trend

	## Dimensions of the data and other useful values
	n <- nrow(x)
	p <- ncol(x)
	q <- ncol(z)
	q1 <- q+1
	p1 <- p+1

	ones <- rep(1,n)
	ones1 <- rep(1,n-1)

	B.se <- 399

	###############################################################

	## PLM

	################################################################

	x1 <- x[,1]
	x2 <- x[,2]
	x <- cbind(x1,x2)
	time.trend <- as.matrix(year - 1949)

	## Estimation of the PLM
	plm.estimate.rot.lcls <- plm(y=y,x=x,z=time.trend,bw.select="rot",reg.type="lcls")
	plm.estimate.lscv.lcls <- plm(y=y,x=x,z=time.trend,bw.select="lscv",reg.type="lcls")

	plm.estimate.rot.llls <- plm(y=y,x=x,z=time.trend,bw.select="rot",reg.type="llls")
	plm.estimate.lscv.llls <- plm(y=y,x=x,z=time.trend,bw.select="lscv",reg.type="llls")

	## residuals	
	plm.residual.rot.lcls <- y - plm.estimate.rot.lcls$fitted
	plm.residual.rot.lcls <- plm.residual.rot.lcls - mean(plm.residual.rot.lcls)
	plm.residual.rot.llls <- y - plm.estimate.rot.llls$fitted
  	plm.residual.rot.llls <- plm.residual.rot.llls - mean(plm.residual.rot.llls)
  
	boot.plm.grad <- matrix(0,n,B.se)
	boot.plm.fit <- matrix(0,n,B.se)

	for (jj in 1:B.se){

		## Wild bootstrap
		unif <- runif(length(plm.residual.rot.llls),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*plm.residual.rot.llls, b*plm.residual.rot.llls)
    		y.new <- plm.estimate.rot.llls$fitted + resid.star

		plm.estimate.rot.llls.star <- plm(y=y.new,x=x,z=time.trend,bw.select="rot",reg.type="llls")

		# inputting the results
		boot.plm.grad[,jj] <- plm.estimate.rot.llls.star$grad
		boot.plm.fit[,jj] <- plm.estimate.rot.llls.star$fitted

	}

	## standard errors
	plm.se.rot.llls <- sapply(1:n,function(i){sd(boot.plm.grad[i,])})
	upper <- plm.estimate.rot.llls$grad + 2*plm.se.rot.llls
	lower <- plm.estimate.rot.llls$grad - 2*plm.se.rot.llls

	## Figure 9.1
	plot(time.trend,plm.estimate.rot.llls$grad,type='l',xlim=c(min(time.trend),max(time.trend)),
		ylim=c(min(lower),max(upper)),
		lwd=2,col="blue",lty=1,xlab="Time Trend",ylab="Gradient")
	lines(time.trend,upper,lwd=2,col="red",lty=2)
	lines(time.trend,lower,lwd=2,col="red",lty=2)

	dev.new()

	#################################################################

	## SPSCM

	#################################################################

	spscm.estimate.rot.lcls <- spscm(y=y,x=x,z=time.trend,bw.select="rot",reg.type="lcls")
	spscm.estimate.lscv.lcls <- spscm(y=y,x=x,z=time.trend,bw.select="lscv",reg.type="lcls")

	spscm.estimate.rot.llls <- spscm(y=y,x=x,z=time.trend,bw.select="rot",reg.type="llls")
	spscm.estimate.lscv.llls <- spscm(y=y,x=x,z=time.trend,bw.select="lscv",reg.type="llls")

	spscm.rts <- spscm.estimate.rot.llls$gradientx[,1] + spscm.estimate.rot.llls$gradientx[,2] 

	## residuals
	spscm.residual.rot.lcls <- y - spscm.estimate.rot.lcls$fitted
  	spscm.residual.rot.lcls <- spscm.residual.rot.lcls - mean(spscm.residual.rot.lcls)
	spscm.residual.rot.llls <- y - spscm.estimate.rot.llls$fitted
  	spscm.residual.rot.llls <- spscm.residual.rot.llls - mean(spscm.residual.rot.llls)
  
	boot.spscm.rts <- matrix(0,n,B.se)

	for (jj in 1:B.se){

		## Wild bootstrap
		unif <- runif(length(spscm.residual.rot.llls),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*spscm.residual.rot.llls, b*spscm.residual.rot.llls)
    		y.new <- spscm.estimate.rot.llls$fitted + resid.star

		spscm.estimate.rot.llls.star <- spscm(y=y.new,x=x,z=time.trend,bw.select="rot",reg.type="llls")

		# inputting the results
		boot.spscm.rts[,jj] <- spscm.estimate.rot.llls.star$gradientx[,1] + spscm.estimate.rot.llls.star$gradientx[,2]

	}

	## standard errors
	spscm.se.rot.llls <- sapply(1:n,function(i){sd(boot.spscm.rts[i,])})
	upper <- spscm.rts + 2*spscm.se.rot.llls
	lower <- spscm.rts - 2*spscm.se.rot.llls

	## Figure 9.2
	plot(time.trend,spscm.rts,type='l',xlim=c(min(time.trend),max(time.trend)),
		ylim=c(min(lower),max(upper)),
		lwd=2,col="blue",lty=1,xlab="Time Trend",ylab="Returns to Scale")
	lines(time.trend,upper,lwd=2,col="red",lty=2)
	lines(time.trend,lower,lwd=2,col="red",lty=2)

	##################################################################

	## Single Index Model

	##################################################################

	single.index.rot <- ichimura(y=y,x=x,bw.select="rot")
	single.index.lscv <- ichimura(y=y,x=x,bw.select="lscv")

	single.beta <- single.index.rot$beta

	single.residual.rot <- y - single.index.rot$fitted
  	single.residual.rot <- single.residual.rot - mean(single.residual.rot)
   
  	###################################################################
  
  	## Additive models
  
  	###################################################################
  
  	additive.rot <- additive(y,x)
  
	additive.residual <- y - additive.rot$fitted
  	additive.residual <- additive.residual - mean(additive.residual)

	## Table 9.1
	m <- matrix(ncol=1, nrow=14)
	colnames(m) <- c("Bandwidth")
	rownames(m) <- c("PLM"," ROT"," LCLS"," LLLS","SPSCM"," ROT"," LCLS",
			" LLLS","Single Index"," ROT"," LCLS","Additive"," First"," Stage")

	m[2,] <- plm.estimate.rot.lcls$h
	m[3,] <- plm.estimate.lscv.lcls$h
	m[4,] <- plm.estimate.lscv.llls$h
	m[6,] <- spscm.estimate.rot.lcls$h
	m[7,] <- spscm.estimate.lscv.lcls$h
	m[8,] <- spscm.estimate.lscv.llls$h
	m[10,] <- single.index.rot$h
	m[11,] <- single.index.lscv$h
	m[13,] <- additive.rot$h1[1]
	m[14,] <- additive.rot$h1[2]

	toLatex(m, digits=4)

	####################################################################

	## Specification testing (Ullah, 1985; Horowitz and Hardle, 1994)

	####################################################################

	## parametric estimates
	p.model.t <- lm(y~x+time.trend)
	p.fit.t <- p.model.t$fitted.values
	p.resid.t <- p.model.t$residuals - mean(p.model.t$residuals)

	p.model <- lm(y~x)
	p.fit <- p.model$fitted.values
	p.resid <- p.model$residuals - mean(p.model$residuals)

	## nonparametric estimates
	x.t <- cbind(x,time.trend)
	h.t <- 1.06*apply(x.t,2,sd)*(n^(-1/7))
	np.model.t <- lcls(y,x.t,h.t)
	np.fit.t <- np.model.t[,1]
	np.resid.t <- y - np.fit.t
	np.resid.t <- np.resid.t - mean(np.resid.t)

	h <- 1.06*apply(x,2,sd)*(n^(-1/6))
	np.model <- lcls(y,x,h)
	np.fit <- np.model[,1]
	np.resid <- y - np.fit
	np.resid <- np.resid - mean(np.resid)

	## initial test statistics
	ullah.plm.p.sp <- (sum(p.resid.t^2)-sum(plm.residual.rot.lcls^2))/sum(plm.residual.rot.lcls^2)
	ullah.plm.sp.np <- (sum(plm.residual.rot.lcls^2)-sum(np.resid.t^2))/sum(np.resid.t^2)
	ullah.si.p.sp <- (sum(p.resid^2)-sum(single.residual.rot^2))/sum(single.residual.rot^2)
	ullah.si.sp.np <- (sum(single.residual.rot^2)-sum(np.resid.t^2))/sum(np.resid.t^2)
	ullah.spscm.p.sp <- (sum(p.resid.t^2)-sum(spscm.residual.rot.lcls^2))/sum(spscm.residual.rot.lcls^2)
	ullah.spscm.sp.np <- (sum(spscm.residual.rot.lcls^2)-sum(np.resid.t^2))/sum(np.resid.t^2)
  	ullah.additive.p.sp <- (sum(p.resid^2)-sum(additive.residual^2))/sum(additive.residual^2)
  	ullah.additive.sp.np <- (sum(additive.residual^2)-sum(np.resid^2))/sum(np.resid^2)

	hh.plm.p.sp <- sum((y-p.fit.t)*(plm.estimate.rot.lcls$fitted-p.fit.t))
	hh.plm.sp.np <- sum((y-plm.estimate.rot.lcls$fitted)*(np.fit.t-plm.estimate.rot.lcls$fitted))
	hh.si.p.sp <- sum((y-p.fit)*(single.index.rot$fitted-p.fit))
	hh.si.sp.np <- sum((y-single.index.rot$fitted)*(np.fit-single.index.rot$fitted))
	hh.spscm.p.sp <- sum((y-p.fit.t)*(spscm.estimate.rot.lcls$fitted-p.fit.t))
	hh.spscm.sp.np <- sum((y-spscm.estimate.rot.lcls$fitted)*(np.fit.t-spscm.estimate.rot.lcls$fitted))
  	hh.additive.p.sp <- sum((y-p.fit)*(additive.rot$fitted-p.fit))
  	hh.additive.sp.np<- sum((y-additive.rot$fitted)*(np.fit-additive.rot$fitted))

	## set up data matricies
	boot.ullah.plm.p.sp <- matrix(0,B.se)
	boot.ullah.plm.sp.np <- matrix(0,B.se)
	boot.ullah.si.p.sp <- matrix(0,B.se)
	boot.ullah.si.sp.np <- matrix(0,B.se)
	boot.ullah.spscm.p.sp <- matrix(0,B.se)
	boot.ullah.spscm.sp.np <- matrix(0,B.se)
	boot.ullah.additive.p.sp <- matrix(0,B.se)
	boot.ullah.additive.sp.np <- matrix(0,B.se)

	boot.hh.plm.p.sp <- matrix(0,B.se)
	boot.hh.plm.sp.np <- matrix(0,B.se)
	boot.hh.si.p.sp <- matrix(0,B.se)
	boot.hh.si.sp.np <- matrix(0,B.se)
	boot.hh.spscm.p.sp <- matrix(0,B.se)
	boot.hh.spscm.sp.np <- matrix(0,B.se)
	boot.hh.additive.p.sp <- matrix(0,B.se)
	boot.hh.additive.sp.np <- matrix(0,B.se)
  
	for (jj in 1:B.se){

		## Wild bootstrap
		unif <- runif(length(p.resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.plm.p <- ifelse(unif <= prob.a, a*p.resid.t, b*p.resid.t)
		resid.plm.sp <- ifelse(unif <= prob.a, a*plm.residual.rot.lcls, b*plm.residual.rot.lcls)
		resid.si.p <- ifelse(unif <= prob.a, a*p.resid, b*p.resid)
		resid.si.sp <- ifelse(unif <= prob.a, a*single.residual.rot, b*single.residual.rot)
		resid.spscm.p <- resid.plm.p
		resid.spscm.sp <- ifelse(unif <= prob.a, a*spscm.residual.rot.lcls, b*spscm.residual.rot.lcls)
    		resid.additive.p <- resid.si.p
    		resid.additive.sp <- ifelse(unif <= prob.a, a*additive.residual, b*additive.residual)

    		y.plm.p <- p.fit.t + resid.plm.p
		y.plm.sp <- plm.estimate.rot.lcls$fitted + resid.plm.sp
		y.si.p <- p.fit + resid.si.p
		y.si.sp <- single.index.rot$fitted + resid.si.sp
		y.spscm.p <- y.plm.p
		y.spscm.sp <- spscm.estimate.rot.lcls$fitted + resid.spscm.sp
    		y.additive.p <- y.si.p
    		y.additive.sp <- additive.rot$fitted + resid.additive.sp

		plm.p.fit.star <- lm(y.plm.p~x+time.trend)$fitted.values
		plm.sp.fit.alt.star <- plm(y=y.plm.p,x=x,z=time.trend,bw.select="rot",reg.type="lcls")$fitted
		plm.sp.fit.null.star <- plm(y=y.plm.sp,x=x,z=time.trend,bw.select="rot",reg.type="lcls")$fitted
		plm.np.fit.star <- lcls(y.plm.sp,x.t,h.t)[,1]

		plm.p.resid.star <- y - plm.p.fit.star
		plm.sp.resid.alt.star <- y - plm.sp.fit.alt.star
		plm.sp.resid.null.star <- y - plm.sp.fit.null.star
		plm.np.resid.star <- y - plm.np.fit.star
    
    		si.bw <- 2.06*sd(p.fit)*(n^(-.2))

		si.p.fit.star <- lm(y.si.p~x)$fitted.values
#		si.sp.fit.alt.star <- ichimura(y=y.si.p,x=x,bw.select="rot")$fitted
#		si.sp.fit.null.star <- ichimura(y=y.si.sp,x=x,bw.select="rot")$fitted
		si.sp.fit.alt.star <- ichimura(y=y.si.p,x=x,h=si.bw)$fitted
		si.sp.fit.null.star <- ichimura(y=y.si.sp,x=x,h=si.bw)$fitted
		si.np.fit.star <- lcls(y.si.sp,x,h)[,1]

		si.p.resid.star <- y - si.p.fit.star
		si.sp.resid.alt.star <- y - si.sp.fit.alt.star
		si.sp.resid.null.star <- y - si.sp.fit.null.star
		si.np.resid.star <- y - si.np.fit.star

		spscm.p.fit.star <- lm(y.spscm.p~x+time.trend)$fitted
		spscm.sp.fit.alt.star <- spscm(y=y.spscm.p,x=x,z=time.trend,bw.select="rot",reg.type="lcls")$fitted
		spscm.sp.fit.null.star <- spscm(y=y.spscm.sp,x=x,z=time.trend,bw.select="rot",reg.type="lcls")$fitted
		spscm.np.fit.star <- lcls(y.spscm.sp,x.t,h.t)[,1]

		spscm.p.resid.star <- y - spscm.p.fit.star
		spscm.sp.resid.alt.star <- y - spscm.sp.fit.alt.star
		spscm.sp.resid.null.star <- y - spscm.sp.fit.null.star
		spscm.np.resid.star <- y - spscm.np.fit.star
   
		additive.p.fit.star <- lm(y.si.p~x)$fitted.values
		additive.sp.fit.alt.star <- additive(y=y.additive.p,x=x)$fitted
		additive.sp.fit.null.star <- additive(y=y.additive.sp,x=x)$fitted
		additive.np.fit.star <- lcls(y.additive.sp,x,h)[,1]
		
		additive.p.resid.star <- y - additive.p.fit.star
		additive.sp.resid.alt.star <- y - additive.sp.fit.alt.star
		additive.sp.resid.null.star <- y - additive.sp.fit.null.star
		additive.np.resid.star <- y - additive.np.fit.star

		# inputting the results
		boot.ullah.plm.p.sp[jj] <- (sum(plm.p.resid.star^2)-sum(plm.sp.resid.alt.star^2))/sum(plm.sp.resid.alt.star^2)
		boot.ullah.plm.sp.np[jj] <- (sum(plm.sp.resid.null.star^2)-sum(plm.np.resid.star^2))/sum(plm.np.resid.star^2)
		boot.ullah.si.p.sp[jj] <- (sum(si.p.resid.star^2)-sum(si.sp.resid.alt.star^2))/sum(si.sp.resid.alt.star^2)
		boot.ullah.si.sp.np[jj] <- (sum(si.sp.resid.null.star^2)-sum(si.np.resid.star^2))/sum(si.np.resid.star^2)
		boot.ullah.spscm.p.sp[jj] <- (sum(spscm.p.resid.star^2)-sum(spscm.sp.resid.alt.star^2))/sum(spscm.sp.resid.alt.star^2)
		boot.ullah.spscm.sp.np[jj] <- (sum(spscm.sp.resid.null.star^2)-sum(spscm.np.resid.star^2))/sum(spscm.np.resid.star^2)
		boot.ullah.additive.p.sp[jj] <- (sum(additive.p.resid.star^2)-sum(additive.sp.resid.alt.star^2))/sum(additive.sp.resid.alt.star^2)
		boot.ullah.additive.sp.np[jj] <- (sum(additive.sp.resid.null.star^2)-sum(additive.np.resid.star^2))/sum(additive.np.resid.star^2)

		boot.hh.plm.p.sp[jj] <- sum((y-plm.p.fit.star)*(plm.sp.fit.alt.star-plm.p.fit.star))
		boot.hh.plm.sp.np[jj] <- sum((y-plm.sp.fit.null.star)*(plm.np.fit.star-plm.sp.fit.null.star))
		boot.hh.si.p.sp[jj] <- sum((y-si.p.fit.star)*(si.sp.fit.alt.star-si.p.fit.star))
		boot.hh.si.sp.np[jj] <- sum((y-si.sp.fit.null.star)*(si.np.fit.star-si.sp.fit.null.star))
		boot.hh.spscm.p.sp[jj] <- sum((y-spscm.p.fit.star)*(spscm.sp.fit.alt.star-spscm.p.fit.star))
		boot.hh.spscm.sp.np[jj] <- sum((y-spscm.sp.fit.null.star)*(spscm.np.fit.star-spscm.sp.fit.null.star))
		boot.hh.additive.p.sp[jj] <- sum((y-additive.p.fit.star)*(additive.sp.fit.alt.star-additive.p.fit.star))
		boot.hh.additive.sp.np[jj] <- sum((y-additive.sp.fit.null.star)*(additive.np.fit.star-additive.sp.fit.null.star))

	}

	## calculate p-values
	p.value.ullah.plm.p.sp <- length(subset(boot.ullah.plm.p.sp,boot.ullah.plm.p.sp>ullah.plm.p.sp))/B.se
	p.value.ullah.plm.sp.np <- length(subset(boot.ullah.plm.sp.np,boot.ullah.plm.sp.np>ullah.plm.sp.np))/B.se
	p.value.ullah.si.p.sp <- length(subset(boot.ullah.si.p.sp,boot.ullah.si.p.sp>ullah.si.p.sp))/B.se
	p.value.ullah.si.sp.np <- length(subset(boot.ullah.si.sp.np,boot.ullah.si.sp.np>ullah.si.sp.np))/B.se
	p.value.ullah.spscm.p.sp <- length(subset(boot.ullah.spscm.p.sp,boot.ullah.spscm.p.sp>ullah.spscm.p.sp))/B.se
	p.value.ullah.spscm.sp.np <- length(subset(boot.ullah.spscm.sp.np,boot.ullah.spscm.sp.np>ullah.spscm.sp.np))/B.se
	p.value.ullah.additive.p.sp <- length(subset(boot.ullah.additive.p.sp,boot.ullah.additive.p.sp>ullah.additive.p.sp))/B.se
	p.value.ullah.additive.sp.np <- length(subset(boot.ullah.additive.sp.np,boot.ullah.additive.sp.np>ullah.additive.sp.np))/B.se

	p.value.hh.plm.p.sp <- length(subset(boot.hh.plm.p.sp,boot.hh.plm.p.sp>hh.plm.p.sp))/B.se
	p.value.hh.plm.sp.np <- length(subset(boot.hh.plm.sp.np,boot.hh.plm.sp.np>hh.plm.sp.np))/B.se
	p.value.hh.si.p.sp <- length(subset(boot.hh.si.p.sp,boot.hh.si.p.sp>hh.si.p.sp))/B.se
	p.value.hh.si.sp.np <- length(subset(boot.hh.si.sp.np,boot.hh.si.sp.np>hh.si.sp.np))/B.se
	p.value.hh.spscm.p.sp <- length(subset(boot.hh.spscm.p.sp,boot.hh.spscm.p.sp>hh.spscm.p.sp))/B.se
	p.value.hh.spscm.sp.np <- length(subset(boot.hh.spscm.sp.np,boot.hh.spscm.sp.np>hh.spscm.sp.np))/B.se
	p.value.hh.additive.p.sp <- length(subset(boot.hh.additive.p.sp,boot.hh.additive.p.sp>hh.additive.p.sp))/B.se
	p.value.hh.additive.sp.np <- length(subset(boot.hh.additive.sp.np,boot.hh.additive.sp.np>hh.additive.sp.np))/B.se

	## Table 9.2
	m <- matrix(ncol=2, nrow=10)
	colnames(m) <- c("P vs SP", "SP vs NP")
	rownames(m) <- c("Ullah"," PLM"," SI"," SPSCM"," Additive","Horowitz and Hardle"," PLM"," SI"," SPSCM"," Additive")

	m[2,] <- c(p.value.ullah.plm.p.sp,p.value.ullah.plm.sp.np)
	m[3,] <- c(p.value.ullah.si.p.sp,p.value.ullah.si.sp.np)
	m[4,] <- c(p.value.ullah.spscm.p.sp,p.value.ullah.spscm.sp.np)
	m[5,] <- c(p.value.ullah.additive.p.sp,p.value.ullah.additive.sp.np)
	m[7,] <- c(p.value.hh.plm.p.sp,p.value.hh.plm.sp.np)
	m[8,] <- c(p.value.hh.si.p.sp,p.value.hh.si.sp.np)
	m[9,] <- c(p.value.hh.spscm.p.sp,p.value.hh.spscm.sp.np)
	m[10,] <- c(p.value.hh.additive.p.sp,p.value.hh.additive.sp.np)

	toLatex(m, digits=4)







