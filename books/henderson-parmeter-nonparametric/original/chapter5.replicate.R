## Code to replicate the examples in Chapter 5 - Regression
## See the relevant source code in the file "chapter5.code.R"

	rm(list=ls())
	set.seed(123456)

	## Libraries
	library(stats)		
	library(memisc)
	library(minqa)
	library(graphics)
	library(micEconCES)
	library(Hmisc)

	## Kernel choice (epanechnikov, biweight, triweight, gaussian)
	kernel = "gaussian"

	## Calling the source code for Chapter 5
	source("sourcecode/chapter5.code.R")
	source("sourcecode/table.R")

	## Data
	dat <- read.csv("data/hp.data.csv", header=TRUE)
   	dat <- subset(dat, complete.cases(dat))
  	attach(dat)

	y <- y/mean(y)
  	k <- k/mean(k)
  	h <- h/mean(h)

	x <- cbind(k,h)
	x.name <- dimnames(x)[[2]]

	## Dimensions of the data and other useful values
	n <- nrow(x)
	q <- ncol(x)
	q1 <- q+1

	qx <- 2*q + (factorial(q)/(factorial(2)*factorial(q-2))) 
	qx1 <- qx+1

	ones <- rep(1,n)
	ones1 <- rep(1,n-1)

	B.se <- 399

	####################################################################
	## Parametric estimation - CD (nls - stats package), 
	##	CES (cesEst - micEconCES package), GQ and GL (lm - stats package)
	####################################################################

	## Cobb-Douglas specification
	## We scale CD because it has issues with nls, but still equal
	cd.est <- nls(y~a1*(x[,1]^a2)*(x[,2]^a3),
					start=list(a1=0.1,a2=0.9,a3=0.1))
	cd.coef <- coef(cd.est)
	cd.fitted <- fitted(cd.est)
	cd.resid <- residuals(cd.est)
	cd.r2 <- (cor(y,cd.fitted))^2
	cd.share.k <- cd.coef[2]
	cd.share.h <- cd.coef[3]
	cd.rts <- cd.share.k+cd.share.h

	## Constant Elasticity of Substitution
	x.ces <- data.frame(y,k,h)
	ces.est <- cesEst("y", c("k","h"),x.ces,
						control=nls.lm.control(maxiter = 1000),
						vrs=TRUE) 
	ces.coef <- coef(ces.est)
	ces.fitted <- fitted(ces.est)
	ces.resid <- residuals(ces.est)
	ces.r2 <-(cor(y,ces.fitted))^2
	ces.share.k <- ces.coef[1]*ces.coef[4]*(ces.coef[2]*k^(-ces.coef[3])+
					(1-ces.coef[2])*h^(-ces.coef[3]))^(-ces.coef[4]/ces.coef[3] - 1)*ces.coef[2]*k^(-ces.coef[3]-1)*(k/ces.fitted)
	ces.share.h <- ces.coef[1]*ces.coef[4]*(ces.coef[2]*k^(-ces.coef[3])+
					(1-ces.coef[2])*h^(-ces.coef[3]))^(-ces.coef[4]/ces.coef[3] - 1)*(1-ces.coef[2])*h^(-ces.coef[3]-1)*(h/ces.fitted)
	ces.rts <- ces.coef[4]	## equal to the sum of the shares

	## Generalized quadratic
	x.gq <- cbind(k,h,(k^2),(h^2),(k*h))
	gq.est <- lm(y~x.gq)
	gq.coef <- coef(gq.est)
	gq.fitted <- fitted(gq.est)
	gq.resid <- residuals(gq.est)
	gq.r2 <- (cor(y,gq.fitted))^2
	gq.share.k <- (gq.coef[2]+2*gq.coef[4]*k+gq.coef[6]*h)*(k/gq.fitted)
	gq.share.h <- (gq.coef[3]+2*gq.coef[5]*h+gq.coef[6]*k)*(h/gq.fitted)
	gq.rts <- gq.share.k+gq.share.h

	## Generalized Leontief
	x.gl <- cbind(k,h,k^(1/2)*h^(1/2))
	gl.est <- lm(y~x.gl)
	gl.coef <- coef(gl.est)
	gl.fitted <- fitted(gl.est)
	gl.resid <- residuals(gl.est)
	gl.r2 <- (cor(y,gl.fitted))^2
	gl.share.k <- (gl.coef[2] + gl.coef[4]*(h^0.5)/(2*k^0.5))*(k/gl.fitted)
	gl.share.h <- (gl.coef[3] + gl.coef[4]*(k^0.5)/(2*h^0.5))*(h/gl.fitted)
	gl.rts <- gl.share.k + gl.share.h

	## Boostrap standard errors for shares and RTS
	boot.cd.share.k <- rep(0,B.se)
	boot.cd.share.h <- rep(0,B.se)
	boot.cd.rts <- rep(0,B.se)

	boot.ces.share.k <- matrix(0,n,B.se)
	boot.ces.share.h <- matrix(0,n,B.se)
	boot.ces.rts <- rep(0,B.se)

	boot.gq.share.k <- matrix(0,n,B.se)
	boot.gq.share.h <- matrix(0,n,B.se)
	boot.gq.rts <- matrix(0,n,B.se)

	boot.gl.share.k <- matrix(0,n,B.se)
	boot.gl.share.h <- matrix(0,n,B.se)
	boot.gl.rts <- matrix(0,n,B.se)

	for (jj in 1:B.se){

    		## Wild bootstrap
		unif <- runif(length(cd.resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		cd.resid.star <- ifelse(unif <= prob.a, a*cd.resid, b*cd.resid)
		ces.resid.star <- ifelse(unif <= prob.a, a*ces.resid, b*ces.resid)
		gq.resid.star <- ifelse(unif <= prob.a, a*gq.resid, b*gq.resid)
		gl.resid.star <- ifelse(unif <= prob.a, a*gl.resid, b*gl.resid)

    		cd.y.new <- cd.fitted + cd.resid.star
    		ces.y.new <- ces.fitted + ces.resid.star
    		gq.y.new <- gq.fitted + gq.resid.star
    		gl.y.new <- gl.fitted + gl.resid.star

		if(jj!=140){
		## CD (scaling is necessary, but the result is equivalent)
		cd.est <- nls(cd.y.new~a1*(x[,1]^a2)*(x[,2]^a3), 
						start=list(a1=0.1,a2=0.9,a3=0.1),nls.control(warnOnly = TRUE,minFactor = 1/3072,maxiter=25))
		}
    		cd.coef <- coef(cd.est)
		cd.share.k.boot <- cd.coef[2]
		cd.share.h.boot <- cd.coef[3]
		cd.rts.boot <- cd.share.k.boot+cd.share.h.boot

		## CES
		x.ces <- data.frame(ces.y.new,k,h)
		ces.est <- cesEst("ces.y.new", c("k","h"),x.ces,
							control=nls.lm.control(maxiter = 1000),
							vrs=TRUE) 
		ces.coef <- coef(ces.est)
		ces.fitted.boot <- fitted(ces.est)
		ces.share.k.boot <- ces.coef[1]*ces.coef[4]*(ces.coef[2]*k^(-ces.coef[3])+
		(1-ces.coef[2])*h^(-ces.coef[3]))^(-ces.coef[4]/ces.coef[3] - 1)*ces.coef[2]*k^(-ces.coef[3]-1)*(k/ces.fitted.boot)
		ces.share.h.boot <- ces.coef[1]*ces.coef[4]*(ces.coef[2]*k^(-ces.coef[3])+
		(1-ces.coef[2])*h^(-ces.coef[3]))^(-ces.coef[4]/ces.coef[3] - 1)*(1-ces.coef[2])*h^(-ces.coef[3]-1)*(h/ces.fitted.boot)
		ces.rts.boot <- ces.coef[4]	## equal to the sum of the shares

		## GQ
		gq.est <- lm(gq.y.new~x.gq)
		gq.coef <- coef(gq.est)
		gq.fitted.boot <- fitted(gq.est)
		gq.share.k.boot <- (gq.coef[2]+2*gq.coef[4]*k+gq.coef[6]*h)*(k/gq.fitted.boot)
		gq.share.h.boot <- (gq.coef[3]+2*gq.coef[5]*h+gq.coef[6]*k)*(h/gq.fitted.boot)
		gq.rts.boot <- gq.share.k.boot+gq.share.h.boot

		## GL
		gl.est <- lm(gl.y.new~x.gl)
		gl.coef <- coef(gl.est)
		gl.fitted.boot <- fitted(gl.est)
		gl.share.k.boot <- (gl.coef[2] + gl.coef[4]*(h^0.5)/(2*k^0.5))*(k/gl.fitted.boot)
		gl.share.h.boot <- (gl.coef[3] + gl.coef[4]*(k^0.5)/(2*h^0.5))*(h/gl.fitted.boot)
		gl.rts.boot <- gl.share.k.boot + gl.share.h.boot

		# inputting the results
		boot.cd.share.k[jj] <- cd.share.k.boot
		boot.cd.share.h[jj] <- cd.share.h.boot
		boot.cd.rts[jj] <- cd.rts.boot

		boot.ces.share.k[,jj] <- ces.share.k.boot
		boot.ces.share.h[,jj] <- ces.share.h.boot
		boot.ces.rts[jj] <- ces.rts.boot

		boot.gq.share.k[,jj] <- gq.share.k.boot
		boot.gq.share.h[,jj] <- gq.share.h.boot
		boot.gq.rts[,jj] <- gq.rts.boot

		boot.gl.share.k[,jj] <- gl.share.k.boot
		boot.gl.share.h[,jj] <- gl.share.h.boot
		boot.gl.rts[,jj] <- gl.rts.boot
	}

	## Calculate Standard Errors
	cd.share.k.se <- sd(boot.cd.share.k)
	cd.share.h.se <- sd(boot.cd.share.h)
	cd.rts.se <- sd(boot.cd.rts)

	ces.share.k.se <- sapply(1:n,function(i){sd(boot.ces.share.k[i,])})
	ces.share.h.se <- sapply(1:n,function(i){sd(boot.ces.share.h[i,])})
	ces.rts.se <- sd(boot.ces.rts)

	gq.share.k.se <- sapply(1:n,function(i){sd(boot.gq.share.k[i,])})
	gq.share.h.se <- sapply(1:n,function(i){sd(boot.gq.share.h[i,])})
	gq.rts.se <- sapply(1:n,function(i){sd(boot.gq.rts[i,])})

	gl.share.k.se <- sapply(1:n,function(i){sd(boot.gl.share.k[i,])})
	gl.share.h.se <- sapply(1:n,function(i){sd(boot.gl.share.h[i,])})
	gl.rts.se <- sapply(1:n,function(i){sd(boot.gl.rts[i,])})


	###################################################
	### Table 5.2
	###################################################
	## CES first
	ces.rts
	ces.rts.se

	x.gr <- cbind(ces.share.k,ces.share.h)
	x.se <- cbind(ces.share.k.se,ces.share.h.se)

	x.g <- matrix(0,ncol(x.gr),4)
	x.e <- matrix(0,ncol(x.gr),4)

	for (jj in 1:ncol(x.gr)){

		x.g[jj,] <- c(mean(x.gr[,jj]), quantile(x.gr[,jj], 0.25), 
			quantile(x.gr[,jj], 0.50), quantile(x.gr[,jj], 0.75))
		x.e[jj,] <- c(x.se[,jj][which.min(abs(mean(x.gr[,jj])-x.gr[,jj]))], 
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.25)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.50)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.75)-x.gr[,jj]))])

	}

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*ncol(x.gr))
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1],"",x.name[2],"")

	rownames(m) <- rowname.holder

	for (jj in 1:ncol(x.gr)){

		m[2*jj-1,] <- round(x.g[jj,],digits=4)
		m[2*jj,] <- round(x.e[jj,], digits=4)

	}

	m.ces <- m

	## GQ
	x.gr <- cbind(gq.share.k,gq.share.h,gq.rts)
	x.se <- cbind(gq.share.k.se,gq.share.h.se,gq.rts.se)

	x.g <- matrix(0,ncol(x.gr),4)
	x.e <- matrix(0,ncol(x.gr),4)

	for (jj in 1:ncol(x.gr)){

		x.g[jj,] <- c(mean(x.gr[,jj]), quantile(x.gr[,jj], 0.25), 
			quantile(x.gr[,jj], 0.50), quantile(x.gr[,jj], 0.75))
		x.e[jj,] <- c(x.se[,jj][which.min(abs(mean(x.gr[,jj])-x.gr[,jj]))], 
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.25)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.50)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.75)-x.gr[,jj]))])

	}

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*ncol(x.gr))
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1],"",x.name[2],"","rts","")

	rownames(m) <- rowname.holder

	for (jj in 1:ncol(x.gr)){

		m[2*jj-1,] <- round(x.g[jj,],digits=4)
		m[2*jj,] <- round(x.e[jj,], digits=4)

	}
	
	m.GQ <- m

	## GL
	x.gr <- cbind(gl.share.k,gl.share.h,gl.rts)
	x.se <- cbind(gl.share.k.se,gl.share.h.se,gl.rts.se)

	x.g <- matrix(0,ncol(x.gr),4)
	x.e <- matrix(0,ncol(x.gr),4)

	for (jj in 1:ncol(x.gr)){

		x.g[jj,] <- c(mean(x.gr[,jj]), quantile(x.gr[,jj], 0.25), 
			quantile(x.gr[,jj], 0.50), quantile(x.gr[,jj], 0.75))
		x.e[jj,] <- c(x.se[,jj][which.min(abs(mean(x.gr[,jj])-x.gr[,jj]))], 
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.25)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.50)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.75)-x.gr[,jj]))])

	}

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*ncol(x.gr))
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1],"",x.name[2],"","rts","")

	rownames(m) <- rowname.holder

	for (jj in 1:ncol(x.gr)){
		m[2*jj-1,] <- round(x.g[jj,],digits=4)
		m[2*jj,] <- round(x.e[jj,], digits=4)
	}
	
	m.GL <- m
	
	## Generate Matrix which to convert to table
	store.par <- matrix(NA,3,24)

	## Store CD results
	store.par[1,3] <- cd.share.k
	store.par[1,4] <- cd.share.k.se
	store.par[2,3] <- cd.share.h
	store.par[2,4] <- cd.share.h.se
	store.par[3,3] <- cd.rts
	store.par[3,4] <- cd.rts.se
	
	## Store CES results
	store.par[1,7:12] <- matrix(m.ces[1:2,2:4],1,6)
	store.par[2,7:12] <- matrix(m.ces[3:4,2:4],1,6)
	store.par[3,9] <- ces.rts
	store.par[3,10] <- ces.rts.se
	
	## Store GQ results
	store.par[1,13:18] <- matrix(m.GQ[1:2,2:4],1,6)
	store.par[2,13:18] <- matrix(m.GQ[3:4,2:4],1,6)
	store.par[3,13:18] <- matrix(m.GQ[5:6,2:4],1,6)	
	
	## Store GL results
	store.par[1,19:24] <- matrix(m.GL[1:2,2:4],1,6)
	store.par[2,19:24] <- matrix(m.GL[3:4,2:4],1,6)
	store.par[3,19:24] <- matrix(m.GL[5:6,2:4],1,6)
	
	Colnames <- c("Q1","Q2","Q3")
	Colnames <- rep(Colnames,4)
  	Colnames[c(1,3)] <- ""
	
	parametric.table <- pretty.table(store.par,wrap.TE=c("("),
									 digits=c(3,3),
									 Rownames=c("K","HL","RTS"),
									 Colnames=c("",Colnames))
	
	R2.row <- round(c(NA,NA,cd.r2,NA,
						 NA,ces.r2,NA,
						 NA,gq.r2,NA,
						 NA,gl.r2,NA),3)
	
	parametric.table <- rbind(parametric.table,R2.row)
		
	toLatex(parametric.table,digits=4)

	####################################################################
	## LCLS - LSCV results
	####################################################################

	## Rule of Thumb for Initial bandwidths (normal reference)
	## Note that there is no theoretical foundation for the regression case
	bw.start <- numeric(q)

	for (j in 1:q){

		bw.start[j] <- 1.06*sd(x[,j])*n^(-1/(4+q))

	}

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.optim <- bobyqa(bw.start,lcls.lscv, lower, upper, y=y, x=x)
 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.lcls.lscv <- bw.optim$par
	bw <- bw.lcls.lscv

	bw <- c(1.1254698,0.9537931)	                                

	## Estimation 
	thetahat <- lcls(y=y,x=x,bw)

	mhat <- thetahat[,1]
	r2 <- (cor(y,mhat))^2

	## Calculating the gradient, shares and RTS
	x.gr <- thetahat[,2:q1]
	x.share <- matrix(0,n,q)
	rts <- matrix(0,n,1)

	for (jj in 1:q){

		x.share[,jj] <- x.gr[,jj]*(x[,jj]/mhat)
		rts <- rts + x.share[,jj]

	}

	## Boostrap standard errors for gradient, shares and RTS
	resid <- y-mhat
	boot.no <- array(NA,c(n,q1,B.se))
	boot.share <- array(NA,c(n,q,B.se))
	boot.rts <- matrix(0,n,B.se)

	for (jj in 1:B.se){

    	## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    		y.new <- mhat+resid.star

		thetahat.star <- lcls(y.new,x,bw)

		mhat.star <- thetahat.star[,1]

		## Calculating the gradient, shares and RTS
		x.gr.star <- thetahat.star[,2:q1]
		x.share.star <- matrix(0,n,q)
		rts.star <- matrix(0,n,1)

		for (j in 1:q){

			x.share.star[,j] <- x.gr.star[,j]*(x[,j]/mhat.star)
			rts.star <- rts.star + x.share.star[,j]

		}

		boot.no[,1:q1,jj] <- thetahat.star
		boot.share[,1:q,jj] <- x.share.star
		boot.rts[,jj] <- rts.star
	}

	grad.se <- matrix(0,n,q1)
	share.se <- matrix(0,n,q)
	rts.se <- matrix(0,n,1)

	## Calculate Standard Errors
	for (j in 1:q1){ 
      		grad.se[,j] <- sapply(1:n,function(i){sd(boot.no[i,j,])})  
	} 
	for (j in 1:q){ 
      		share.se[,j] <- sapply(1:n,function(i){sd(boot.share[i,j,])})        
	} 
	rts.se <- sapply(1:n,function(i){sd(boot.rts[i,])}) 
	
	## Print latex tables
	## Bandwidths
	ub <- numeric(q)
	relevant <- numeric(q)

	for (jj in 1:q){

		ub[jj] <- 2*sd(x[,jj])
		relevant[jj] <- ifelse(bw[jj] <= ub[jj], "Yes", "No")

	}

	m <- matrix(ncol=3, nrow=q+3)
	colnames(m) <- c("Bandwidth", "UB", "Relevant")
	rownames(m) <- c(x.name,"","n","R^2")

	m[,1] <- c(round(bw, digits=2),"","","")
	m[,2] <- c(round(ub, digits=2),"",n,round(r2,digits=2))
	m[,3] <- c(relevant,"","","")

	toLatex(m, digits=4)
	
	## Gradients
	## Mean and quartile estimates
	x.se <- grad.se[,2:q1]	

	x.g <- matrix(0,q,4)
	x.e <- matrix(0,q,4)

	for (jj in 1:q){

		x.g[jj,] <- c(mean(x.gr[,jj]), quantile(x.gr[,jj], 0.25), 
			quantile(x.gr[,jj], 0.50), quantile(x.gr[,jj], 0.75))
		x.e[jj,] <- c(x.se[,jj][which.min(abs(mean(x.gr[,jj])-x.gr[,jj]))], 
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.25)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.50)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.75)-x.gr[,jj]))])

	}

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(x.g[jj,],digits=4)
		m[2*jj,] <- round(x.e[jj,], digits=4)

	}

	toLatex(m, digits=4)

	## Shares and RTS
	## Mean and quartile estimates
	share.g <- matrix(0,q,4)
	share.e <- matrix(0,q,4)

	for (jj in 1:q){

		share.g[jj,] <- c(mean(x.share[,jj]), quantile(x.share[,jj], 0.25), 
			quantile(x.share[,jj], 0.50), quantile(x.share[,jj], 0.75))
		share.e[jj,] <- c(share.se[,jj][which.min(abs(mean(x.share[,jj])-x.share[,jj]))], 
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.25)-x.share[,jj]))],
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.50)-x.share[,jj]))],
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.75)-x.share[,jj]))])

	}

	rts.g <- matrix(0,1,4)
	rts.e <- matrix(0,1,4)

	rts.g <- c(mean(rts), quantile(rts, 0.25), 
		quantile(rts, 0.50), quantile(rts, 0.75))
	rts.e <- c(rts.se[which.min(abs(mean(rts)-rts))], 
		rts.se[which.min(abs(quantile(rts, 0.25)-rts))],
		rts.se[which.min(abs(quantile(rts, 0.50)-rts))],
		rts.se[which.min(abs(quantile(rts, 0.75)-rts))])

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q1)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rowname.holder <- c(rowname.holder,"rts","")

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(share.g[jj,],digits=4)
		m[2*jj,] <- round(share.e[jj,], digits=4)

	}

	m[(2*q1-1),] <- round(rts.g,digits=4)
	m[(2*q1),] <- round(rts.e,digits=4)

	toLatex(m, digits=4)

	###################################################
	### Figure 5.7
	###################################################

	## Counterfactual estimates (fixing H at the median value) 
	x.counter <- x
	x.counter[,2] <- median(x[,2]) 
	n.eval <- nrow(x.counter)
	thetahat.counter <- lcls.counter(y=y,x=x,x.eval=x.counter,bw)

	mhat.counter <- thetahat.counter[,1]

	## Boostrap standard errors
	resid.counter <- y-mhat.counter
	boot.no.counter <- array(NA,c(n.eval,q1,B.se))

	for (jj in 1:B.se){

    		## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid.counter, b*resid.counter)

    		y.new <- mhat.counter+resid.star

		thetahat.star <- lcls.counter(y.new,x,x.counter,bw)

		boot.no.counter[,1:q1,jj] <- thetahat.star

	}

	grad.se.counter <- matrix(0,n.eval,q1)

	## Calculate Standard Errors
	for (j in 1:q1){ 

      	grad.se.counter[,j] <- sapply(1:n.eval,function(i){sd(boot.no.counter[i,j,])}) 
        
      } 

	## Two-dimensional regression surface plots
	dev.new()
	mhat.upper.counter <- mhat.counter + 2*grad.se.counter[,1]
	mhat.lower.counter <- mhat.counter - 2*grad.se.counter[,1]
	xfx <- cbind(x[,1],mhat.counter)[order(x[,1],mhat.counter),]
	xfxu <- cbind(x[,1],mhat.upper.counter)[order(x[,1],mhat.upper.counter),]
	xfxl <- cbind(x[,1],mhat.lower.counter)[order(x[,1],mhat.lower.counter),]
	plot(xfx[,1],xfx[,2],type="l", lwd=2, ylab="Y", xlab="K",xlim=c(0,30),ylim=c(0,18))
	lines(xfxu[,1],xfxu[,2],type='l',lwd=2,lty=2,col="red")
	lines(xfxl[,1],xfxl[,2],type='l',lwd=2,lty=2,col="red")
	dev.new()

	###################################################
	### Table 5.7 (parametric & LCLS results only)
	###################################################
	## Out-of-sample forecasts
	## We are scaling the parametric results here because it is easier to compare
	x.train <- subset(x,year<2005)
	y.train <- subset(y,year<2005)
	x.forecast <- subset(x,year==2005)
	y.forecast <- subset(y,year==2005)

	## Parametric models first
	## Cobb-Douglas specification
	cd.est <- nls(y.train~a1*(x.train[,1]^a2)*(x.train[,2]^a3),start=list(a1=1,a2=0.3,a3=0.7))
	cd.coef <- coef(cd.est)
	cd.fit.out <- cd.coef[1]*(x.forecast[,1]^cd.coef[2])*(x.forecast[,2]^cd.coef[3])
	cd.resid.out <- y.forecast - cd.fit.out

	## Constant Elasticity of Substitution
	x.ces <- data.frame(y.train,x.train[,1],x.train[,2])
	ces.est <- cesEst("y.train", c("x.train...1.","x.train...2."),x.ces,control=nls.lm.control(maxiter = 1000),vrs=TRUE) 
	ces.coef <- coef(ces.est)
	ces.fit.out <- ces.coef[1]*(ces.coef[2]*x.forecast[,1]^(-ces.coef[3]) + (1-ces.coef[2])*x.forecast[,2]^(-ces.coef[3]))^(-ces.coef[4]/ces.coef[3])
	ces.resid.out <- y.forecast - ces.fit.out

	## Generalized quadratic
	x.gq <- cbind(x.train[,1],x.train[,2],(x.train[,1]^2),(x.train[,2]^2),(x.train[,1]*x.train[,2]))
	gq.est <- lm(y.train~x.gq)
	gq.coef <- coef(gq.est)
	x.gq <- cbind(rep(1,length(y.forecast)),x.forecast[,1],x.forecast[,2],(x.forecast[,1]^2),(x.forecast[,2]^2),(x.forecast[,1]*x.forecast[,2]))
	gq.fit.out <- x.gq%*%gq.coef
	gq.resid.out <- y.forecast - gq.fit.out
	gq.rss.out <- sum(gq.resid.out^2)

	## Generalized Leontief
	x.gl <- cbind(x.train[,1],x.train[,2],x.train[,1]^(1/2)*x.train[,2]^(1/2))
	gl.est <- lm(y.train~x.gl)
	gl.coef <- coef(gl.est)
	x.gl <- cbind(rep(1,length(y.forecast)),x.forecast[,1],x.forecast[,2],x.forecast[,1]^(1/2)*x.forecast[,2]^(1/2))
	gl.fit.out <- x.gl%*%gl.coef
	gl.resid.out <- y.forecast - gl.fit.out

	## Nonparametric prediction
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.train <- bobyqa(bw.start,lcls.lscv,lower,upper,y=y.train,x=x.train)
 	bw.train <- bw.train$par
	np.forecast <- lcls.counter(y=y.train,x=x.train,x.eval=x.forecast,bw.train)
	np.resid <- y.forecast - np.forecast[,1]

	## Comparisons
	cd.r2 <- (cor(y.forecast,cd.fit.out))^2
	ces.r2 <- (cor(y.forecast,ces.fit.out))^2
	gq.r2 <- (cor(y.forecast,gq.fit.out))^2
	gl.r2 <- (cor(y.forecast,gl.fit.out))^2
	np.r2 <- (cor(y.forecast,np.forecast[,1]))^2

	cd.rss.out <- sum(cd.resid.out^2)
	ces.rss.out <- sum(ces.resid.out^2)
	gq.rss.out <- sum(gq.resid.out^2)
	gl.rss.out <- sum(gl.resid.out^2)
	np.rss.out <- sum(np.resid^2)

	cd.mae <- (1/length(y.forecast))*sum(abs(cd.resid.out))
	ces.mae <- (1/length(y.forecast))*sum(abs(ces.resid.out))
	gq.mae <- (1/length(y.forecast))*sum(abs(gq.resid.out))
	gl.mae <- (1/length(y.forecast))*sum(abs(gl.resid.out))
	np.mae <- (1/length(y.forecast))*sum(abs(np.resid))

	cd.mape <- (1/length(y.forecast))*sum(abs(cd.resid.out/y.forecast))
	ces.mape <- (1/length(y.forecast))*sum(abs(ces.resid.out/y.forecast))
	gq.mape <- (1/length(y.forecast))*sum(abs(gq.resid.out/y.forecast))
	gl.mape <- (1/length(y.forecast))*sum(abs(gl.resid.out/y.forecast))
	np.mape <- (1/length(y.forecast))*sum(abs(np.resid/y.forecast))

	cbind(cd.r2,ces.r2,gq.r2,gl.r2,np.r2)
	cbind(cd.rss.out,ces.rss.out,gq.rss.out,gl.rss.out,np.rss.out)
	cbind(cd.mae,ces.mae,gq.mae,gl.mae,np.mae)
	cbind(cd.mape,ces.mape,gq.mape,gl.mape,np.mape)

	####################################################################
	## LLLS - LSCV 
	####################################################################

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.optim <- bobyqa(bw.start,llls.lscv, lower, upper,y=y,x=x)

 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.llls.lscv <- bw.optim$par
	bw <- bw.llls.lscv

	bw <- c(2.631145,1.853628) ## cannot seem to replicate this at the moment

	## Estimation 
	thetahat <- llls(y=y,x=x,bw)

	mhat <- thetahat[,1]
	r2 <- (cor(y,mhat))^2

	## Calculating the gradient, shares and RTS
	x.gr <- thetahat[,2:q1]
	x.share <- matrix(0,n,q)
	rts <- matrix(0,n,1)

	for (jj in 1:q){

		x.share[,jj] <- x.gr[,jj]*(x[,jj]/mhat)
		rts <- rts + x.share[,jj]

	}

	## Boostrap standard errors for gradient, shares and RTS
	resid <- y-mhat
	boot.no <- array(NA,c(n,q1,B.se))
	boot.share <- array(NA,c(n,q,B.se))
	boot.rts <- matrix(0,n,B.se)

	for (jj in 1:B.se){

    		## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    		y.new <- mhat+resid.star

		thetahat.star <- llls(y.new,x,bw)

		mhat.star <- thetahat.star[,1]

		## Calculating the gradient, shares and RTS
		x.gr.star <- thetahat.star[,2:q1]
		x.share.star <- matrix(0,n,q)
		rts.star <- matrix(0,n,1)

		for (j in 1:q){

			x.share.star[,j] <- x.gr.star[,j]*(x[,j]/mhat.star)
			rts.star <- rts.star + x.share.star[,j]

		}

		boot.no[,1:q1,jj] <- thetahat.star
		boot.share[,1:q,jj] <- x.share.star
		boot.rts[,jj] <- rts.star
	}

	grad.se <- matrix(0,n,q1)
	share.se <- matrix(0,n,q)
	rts.se <- matrix(0,n,1)

	## Calculate Standard Errors
	for (j in 1:q1){ 
      		grad.se[,j] <- sapply(1:n,function(i){sd(boot.no[i,j,])})  
	} 
	for (j in 1:q){ 
      		share.se[,j] <- sapply(1:n,function(i){sd(boot.share[i,j,])})        
	} 
	rts.se <- sapply(1:n,function(i){sd(boot.rts[i,])}) 	

	## Print latex tables
	## Bandwidths
	ub <- numeric(q)
	linear <- numeric(q)

	for (jj in 1:q){

		ub[jj] <- 2*sd(x[,jj])
		linear[jj] <- ifelse(bw[jj] <= ub[jj], "No", "Yes")

	}

	m <- matrix(ncol=3, nrow=q+3)
	colnames(m) <- c("Bandwidth", "UB", "Linear")
	rownames(m) <- c(x.name,"","n","R^2")

	m[,1] <- c(round(bw, digits=2),"","","")
	m[,2] <- c(round(ub, digits=2),"",n,round(r2,digits=2))
	m[,3] <- c(linear,"","","")

	toLatex(m, digits=4)

	## Gradients
	## Mean and quartile estimates
	x.se <- grad.se[,2:q1]	

	x.g <- matrix(0,q,4)
	x.e <- matrix(0,q,4)

	for (jj in 1:q){

		x.g[jj,] <- c(mean(x.gr[,jj]), quantile(x.gr[,jj], 0.25), 
			quantile(x.gr[,jj], 0.50), quantile(x.gr[,jj], 0.75))
		x.e[jj,] <- c(x.se[,jj][which.min(abs(mean(x.gr[,jj])-x.gr[,jj]))], 
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.25)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.50)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.75)-x.gr[,jj]))])

	}

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(x.g[jj,],digits=4)
		m[2*jj,] <- round(x.e[jj,], digits=4)

	}

	toLatex(m, digits=4)

	## Shares and RTS
	## Mean and quartile estimates
	share.g <- matrix(0,q,4)
	share.e <- matrix(0,q,4)

	for (jj in 1:q){

		share.g[jj,] <- c(mean(x.share[,jj]), quantile(x.share[,jj], 0.25), 
			quantile(x.share[,jj], 0.50), quantile(x.share[,jj], 0.75))
		share.e[jj,] <- c(share.se[,jj][which.min(abs(mean(x.share[,jj])-x.share[,jj]))], 
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.25)-x.share[,jj]))],
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.50)-x.share[,jj]))],
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.75)-x.share[,jj]))])

	}

	rts.g <- matrix(0,1,4)
	rts.e <- matrix(0,1,4)

	rts.g <- c(mean(rts), quantile(rts, 0.25), 
		quantile(rts, 0.50), quantile(rts, 0.75))
	rts.e <- c(rts.se[which.min(abs(mean(rts)-rts))], 
		rts.se[which.min(abs(quantile(rts, 0.25)-rts))],
		rts.se[which.min(abs(quantile(rts, 0.50)-rts))],
		rts.se[which.min(abs(quantile(rts, 0.75)-rts))])

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q1)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rowname.holder <- c(rowname.holder,"rts","")

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(share.g[jj,],digits=4)
		m[2*jj,] <- round(share.e[jj,], digits=4)

	}

	m[(2*q1-1),] <- round(rts.g,digits=4)
	m[(2*q1),] <- round(rts.e,digits=4)

	toLatex(m, digits=4)

	###################################################
	### Figure 5.9
	###################################################
	
	x.u <- matrix(ncol=q, nrow=n)
	x.l <- matrix(ncol=q, nrow=n)

	x.u.max <- numeric(q)
	x.l.min <- numeric(q)

	x.gr.max <- numeric(q)
	x.gr.min <- numeric(q)
	
	par(mfrow=c(1,2))
	for (jj in 1:q){

		x.u[,jj] <- x.gr[,jj] + 2*x.se[,jj]
		x.l[,jj] <- x.gr[,jj] - 2*x.se[,jj]

		x.u.max[jj] <- (max(x.u[,jj]))
		x.l.min[jj] <- (min(x.l[,jj]))

		x.gr.max[jj] <- (max(x.gr[,jj]))
		x.gr.min[jj] <- (min(x.gr[,jj]))

		plot(x.gr[,jj],x.gr[,jj],pch=24, xlim=c(x.gr.min[jj],x.gr.max[jj]),
			ylim=c(x.l.min[jj],x.u.max[jj]),cex=0.7, col=1, ylab=x.name[jj], 
			xlab=x.name[jj], main="45 Degree Gradient Plot",bty="n")
		points(x.gr[,jj],x.u[,jj],col=2, pch=24, cex=0.7)
		points(x.gr[,jj],x.l[,jj],col=3, pch=24, cex=0.7)
		abline(h=0)
		abline(v=0)
		box(col="white")
	}

	dev.new()

	###################################################
	### Figure 5.10
	###################################################
		
	jj <- 2

	fx<-numeric(n)
	hh<-1.06*sd(x.share[,jj])*n^(-.2)

	for (j in 1:n){

		dx <- (x.share[,jj] - x.share[j,jj])/hh
		k.dx <- kk(dx)
		fx[j] <- sum(k.dx)/(n*hh)

	}

	xfx <- cbind(x.share[,jj],fx)[order(x.share[,jj], fx),]
	plot(xfx[,1],xfx[,2],type="l", lwd=2, ylab="density", xlab="HL",xlim=c(-5,5))
	dev.new()

	###################################################
	### Table 5.5
	###################################################
	## Percentage positive (or negative) and significant (or insignificant)
	per.pos <- matrix(0,q,2)
	per.pos.sig <- matrix(0,q,2)

	for (jj in 1:q){

		per.pos[jj,1] <- (1/n)*sum(ifelse(x.gr[,jj]>0,1,0))
		per.pos[jj,2] <- (1/n)*sum(ifelse(x.gr[,jj]<0,1,0))

		per.pos.sig[jj,1] <- (1/n)*sum(ifelse(x.gr[,jj]-2*grad.se[,jj]>0,1,0))
		per.pos.sig[jj,2] <- (1/n)*sum(ifelse(x.gr[,jj]+2*grad.se[,jj]<0,1,0))

	}

	## Create a latex table
	m <- matrix(ncol=2, nrow=2*q)
	colnames(m) <- c("positive", "negative")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(per.pos[jj,],digits=4)
		m[2*jj,] <- round(per.pos.sig[jj,], digits=4)

	}

	toLatex(m, digits=4)

	###################################################
	### Table 5.7 (for LLLS)
	###################################################
	## Out-of-sample forecasts
	x.train <- subset(x,year<2005)
	y.train <- subset(y,year<2005)
	x.forecast <- subset(x,year==2005)
	y.forecast <- subset(y,year==2005)

	## Nonparametric prediction
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.train <- bobyqa(bw.start,llls.lscv,lower,upper,control=list(npt=4*n),y=y.train,x=x.train)
 	bw.train <- bw.train$par
	np.forecast <- llls.counter(y=y.train,x=x.train,x.eval=x.forecast,bw.train)
	np.resid <- y.forecast - np.forecast[,1]

	## Comparisons
	np.r2 <- (cor(y.forecast,np.forecast[,1]))^2
	np.rss.out <- sum(np.resid^2)
	np.mae <- (1/length(y.forecast))*sum(abs(np.resid))
	np.mape <- (1/length(y.forecast))*sum(abs(np.resid/y.forecast))

	cbind(cd.r2,ces.r2,gq.r2,gl.r2,np.r2)
	cbind(cd.rss.out,ces.rss.out,gq.rss.out,gl.rss.out,np.rss.out)
	cbind(cd.mae,ces.mae,gq.mae,gl.mae,np.mae)
	cbind(cd.mape,ces.mape,gq.mape,gl.mape,np.mape)

	####################################################################
	## LQLS - LSCV
	####################################################################

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.optim <- bobyqa(bw.start,lqls.lscv, lower, upper, y=y, x=x)
 
 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.lqls.lscv <- bw.optim$par
	bw <- bw.lqls.lscv	

	bw <- c(4.698083,8.120611)	## currently cannot replicate this result

	## Estimation 
	thetahat <- lqls(y=y,x=x,bw)

	mhat <- thetahat[,1]
	r2 <- (cor(y,mhat))^2

	## Calculating the gradient, shares and RTS
	x.gr <- thetahat[,2:q1]
	x.share <- matrix(0,n,q)
	rts <- matrix(0,n,1)

	for (jj in 1:q){

		x.share[,jj] <- x.gr[,jj]*(x[,jj]/mhat)
		rts <- rts + x.share[,jj]

	}

	## Boostrap standard errors for gradient, shares and RTS
	resid <- y-mhat
	boot.no <- array(NA,c(n,q1,B.se))
	boot.share <- array(NA,c(n,q,B.se))
	boot.rts <- matrix(0,n,B.se)

	for (jj in 1:B.se){

    		## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    		y.new <- mhat+resid.star

		thetahat.star <- lqls(y.new,x,bw)

		mhat.star <- thetahat.star[,1]

		## Calculating the gradient, shares and RTS
		x.gr.star <- thetahat.star[,2:q1]
		x.share.star <- matrix(0,n,q)
		rts.star <- matrix(0,n,1)

		for (j in 1:q){

			x.share.star[,j] <- x.gr.star[,j]*(x[,j]/mhat.star)
			rts.star <- rts.star + x.share.star[,j]

		}

		boot.no[,1:q1,jj] <- thetahat.star[,1:q1]
		boot.share[,1:q,jj] <- x.share.star
		boot.rts[,jj] <- rts.star
	}

	grad.se <- matrix(0,n,q1)
	share.se <- matrix(0,n,q)
	rts.se <- matrix(0,n,1)

	## Calculate Standard Errors
	for (j in 1:q1){ 
      		grad.se[,j] <- sapply(1:n,function(i){sd(boot.no[i,j,])})  
	} 
	for (j in 1:q){ 
      		share.se[,j] <- sapply(1:n,function(i){sd(boot.share[i,j,])})        
	} 
	rts.se <- sapply(1:n,function(i){sd(boot.rts[i,])}) 
	
	## Print latex tables
	## Bandwidths
	ub <- numeric(q)
	relevant <- numeric(q)

	for (jj in 1:q){

		ub[jj] <- 2*sd(x[,jj])
		relevant[jj] <- ifelse(bw[jj] >= ub[jj], "Yes", "No")

	}

	m <- matrix(ncol=3, nrow=q+3)
	colnames(m) <- c("Bandwidth", "UB", "Quadratic")
	rownames(m) <- c(x.name,"","n","R^2")

	m[,1] <- c(round(bw, digits=2),"","","")
	m[,2] <- c(round(ub, digits=2),"",n,round(r2,digits=2))
	m[,3] <- c(relevant,"","","")

	toLatex(m, digits=4)

	## Gradients
	## Mean and quartile estimates
	x.se <- grad.se[,2:q1]	

	x.g <- matrix(0,q,4)
	x.e <- matrix(0,q,4)

	for (jj in 1:q){

		x.g[jj,] <- c(mean(x.gr[,jj]), quantile(x.gr[,jj], 0.25), 
			quantile(x.gr[,jj], 0.50), quantile(x.gr[,jj], 0.75))
		x.e[jj,] <- c(x.se[,jj][which.min(abs(mean(x.gr[,jj])-x.gr[,jj]))], 
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.25)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.50)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.75)-x.gr[,jj]))])

	}

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(x.g[jj,],digits=4)
		m[2*jj,] <- round(x.e[jj,], digits=4)

	}

	toLatex(m, digits=4)

	## Shares and RTS
	## Mean and quartile estimates
	share.g <- matrix(0,q,4)
	share.e <- matrix(0,q,4)

	for (jj in 1:q){

		share.g[jj,] <- c(mean(x.share[,jj]), quantile(x.share[,jj], 0.25), 
			quantile(x.share[,jj], 0.50), quantile(x.share[,jj], 0.75))
		share.e[jj,] <- c(share.se[,jj][which.min(abs(mean(x.share[,jj])-x.share[,jj]))], 
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.25)-x.share[,jj]))],
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.50)-x.share[,jj]))],
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.75)-x.share[,jj]))])

	}

	rts.g <- matrix(0,1,4)
	rts.e <- matrix(0,1,4)

	rts.g <- c(mean(rts), quantile(rts, 0.25), 
		quantile(rts, 0.50), quantile(rts, 0.75))
	rts.e <- c(rts.se[which.min(abs(mean(rts)-rts))], 
		rts.se[which.min(abs(quantile(rts, 0.25)-rts))],
		rts.se[which.min(abs(quantile(rts, 0.50)-rts))],
		rts.se[which.min(abs(quantile(rts, 0.75)-rts))])

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q1)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rowname.holder <- c(rowname.holder,"rts","")

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(share.g[jj,],digits=4)
		m[2*jj,] <- round(share.e[jj,], digits=4)

	}

	m[(2*q1-1),] <- round(rts.g,digits=4)
	m[(2*q1),] <- round(rts.e,digits=4)

	toLatex(m, digits=4)

	###################################################
	### Figure 5.8
	###################################################
	## 3-D graphs without standard errors
  	## Start with counterfactual estimation over a grid of points
	## Set up evaluation grid for points
	n.grid <- 50
	x1.seq <- seq(min(x[,1]),max(x[,1]),length=n.grid)
	x2.seq <- seq(min(x[,2]),max(x[,2]),length=n.grid)
	x.eval.counter <- as.matrix(expand.grid(x1.seq,x2.seq))
	n.eval <- nrow(x.eval.counter)
	
	thetahat.counter <- lqls.counter(y=y,x=x,x.eval=x.eval.counter,h=bw)

	mhat.counter <- thetahat.counter[,1]
	mhat.counter <- matrix(mhat.counter, n.grid, n.grid)

	zlim <- c(min(mhat.counter),max(mhat.counter))
	
	persp(x1.seq,x2.seq,mhat.counter,
			col="lightblue",
			ticktype="detailed",
			ylab="K",xlab="H",zlab="Y",
			zlim=zlim,
			theta=315,phi=30)
	dev.new()

	## Nonparametric prediction for Table 5.7
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.train <- bobyqa(bw.start,lqls.lscv,lower,upper,control=list(npt=4*n),y=y.train,x=x.train)
 	bw.train <- bw.train$par
	np.forecast <- lqls.counter(y=y.train,x=x.train,x.eval=x.forecast,bw.train)
	np.resid <- y.forecast - np.forecast[,1]

	## Comparisons
	np.r2 <- (cor(y.forecast,np.forecast[,1]))^2
	np.rss.out <- sum(np.resid^2)
	np.mae <- (1/length(y.forecast))*sum(abs(np.resid))
	np.mape <- (1/length(y.forecast))*sum(abs(np.resid/y.forecast))

	cbind(cd.r2,ces.r2,gq.r2,gl.r2,np.r2)
	cbind(cd.rss.out,ces.rss.out,gq.rss.out,gl.rss.out,np.rss.out)
	cbind(cd.mae,ces.mae,gq.mae,gl.mae,np.mae)
	cbind(cd.mape,ces.mape,gq.mape,gl.mape,np.mape)

	####################################################################
	## LCLS - AICc results
	####################################################################

	## Rule of Thumb for Initial bandwidths (normal reference)
	## Note that there is no theoretical foundation for the regression case
	bw.start <- numeric(q)

	for (j in 1:q){

		bw.start[j] <- 1.06*sd(x[,j])*n^(-1/(4+q))

	}

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.optim <- bobyqa(bw.start,lcls.aicc, lower, upper, y=y, x=x)
 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.aicc.lscv <- bw.optim$par
	bw <- bw.aicc.lscv	 

	bw <- c(0.197575,0.824810) 	## currently cannot replicate this result                               

	## Estimation 
	thetahat <- lcls(y=y,x=x,bw)

	mhat <- thetahat[,1]
	r2 <- (cor(y,mhat))^2

	## Calculating the gradient, shares and RTS
	x.gr <- thetahat[,2:q1]
	x.share <- matrix(0,n,q)
	rts <- matrix(0,n,1)

	for (jj in 1:q){

		x.share[,jj] <- x.gr[,jj]*(x[,jj]/mhat)
		rts <- rts + x.share[,jj]

	}

	## Boostrap standard errors for gradient, shares and RTS
	resid <- y-mhat
	boot.no <- array(NA,c(n,q1,B.se))
	boot.share <- array(NA,c(n,q,B.se))
	boot.rts <- matrix(0,n,B.se)

	for (jj in 1:B.se){

    	## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    		y.new <- mhat+resid.star

		thetahat.star <- lcls(y.new,x,bw)

		mhat.star <- thetahat.star[,1]

		## Calculating the gradient, shares and RTS
		x.gr.star <- thetahat.star[,2:q1]
		x.share.star <- matrix(0,n,q)
		rts.star <- matrix(0,n,1)

		for (j in 1:q){

			x.share.star[,j] <- x.gr.star[,j]*(x[,j]/mhat.star)
			rts.star <- rts.star + x.share.star[,j]

		}

		boot.no[,1:q1,jj] <- thetahat.star
		boot.share[,1:q,jj] <- x.share.star
		boot.rts[,jj] <- rts.star
	}

	grad.se <- matrix(0,n,q1)
	share.se <- matrix(0,n,q)
	rts.se <- matrix(0,n,1)

	## Calculate Standard Errors
	for (j in 1:q1){ 
      		grad.se[,j] <- sapply(1:n,function(i){sd(boot.no[i,j,])})  
	} 
	for (j in 1:q){ 
      		share.se[,j] <- sapply(1:n,function(i){sd(boot.share[i,j,])})        
	} 
	rts.se <- sapply(1:n,function(i){sd(boot.rts[i,])}) 
	
	## Print latex tables
	## Bandwidths
	ub <- numeric(q)
	relevant <- numeric(q)

	for (jj in 1:q){

		ub[jj] <- 2*sd(x[,jj])
		relevant[jj] <- ifelse(bw[jj] <= ub[jj], "Yes", "No")

	}

	m <- matrix(ncol=3, nrow=q+3)
	colnames(m) <- c("Bandwidth", "UB", "Relevant")
	rownames(m) <- c(x.name,"","n","R^2")

	m[,1] <- c(round(bw, digits=2),"","","")
	m[,2] <- c(round(ub, digits=2),"",n,round(r2,digits=2))
	m[,3] <- c(relevant,"","","")

	toLatex(m, digits=4)
	
	## Gradients
	## Mean and quartile estimates
	x.se <- grad.se[,2:q1]	

	x.g <- matrix(0,q,4)
	x.e <- matrix(0,q,4)

	for (jj in 1:q){

		x.g[jj,] <- c(mean(x.gr[,jj]), quantile(x.gr[,jj], 0.25), 
			quantile(x.gr[,jj], 0.50), quantile(x.gr[,jj], 0.75))
		x.e[jj,] <- c(x.se[,jj][which.min(abs(mean(x.gr[,jj])-x.gr[,jj]))], 
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.25)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.50)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.75)-x.gr[,jj]))])

	}

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(x.g[jj,],digits=4)
		m[2*jj,] <- round(x.e[jj,], digits=4)

	}

	toLatex(m, digits=4)

	## Shares and RTS
	## Mean and quartile estimates
	share.g <- matrix(0,q,4)
	share.e <- matrix(0,q,4)

	for (jj in 1:q){

		share.g[jj,] <- c(mean(x.share[,jj]), quantile(x.share[,jj], 0.25), 
			quantile(x.share[,jj], 0.50), quantile(x.share[,jj], 0.75))
		share.e[jj,] <- c(share.se[,jj][which.min(abs(mean(x.share[,jj])-x.share[,jj]))], 
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.25)-x.share[,jj]))],
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.50)-x.share[,jj]))],
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.75)-x.share[,jj]))])

	}

	rts.g <- matrix(0,1,4)
	rts.e <- matrix(0,1,4)

	rts.g <- c(mean(rts), quantile(rts, 0.25), 
		quantile(rts, 0.50), quantile(rts, 0.75))
	rts.e <- c(rts.se[which.min(abs(mean(rts)-rts))], 
		rts.se[which.min(abs(quantile(rts, 0.25)-rts))],
		rts.se[which.min(abs(quantile(rts, 0.50)-rts))],
		rts.se[which.min(abs(quantile(rts, 0.75)-rts))])

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q1)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rowname.holder <- c(rowname.holder,"rts","")

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(share.g[jj,],digits=4)
		m[2*jj,] <- round(share.e[jj,], digits=4)

	}

	m[(2*q1-1),] <- round(rts.g,digits=4)
	m[(2*q1),] <- round(rts.e,digits=4)

	toLatex(m, digits=4)

	####################################################################
	## LLLS - AICC 
	####################################################################

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.optim <- bobyqa(bw.start,llls.aicc, lower, upper,y=y,x=x)

 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.llls.aicc <- bw.optim$par
	bw <- bw.llls.aicc

	bw <- c(0.7112662,0.2651623) ## cannot seem to replicate this at the moment

	## Estimation 
	thetahat <- llls(y=y,x=x,bw)

	mhat <- thetahat[,1]
	r2 <- (cor(y,mhat))^2

	## Calculating the gradient, shares and RTS
	x.gr <- thetahat[,2:q1]
	x.share <- matrix(0,n,q)
	rts <- matrix(0,n,1)

	for (jj in 1:q){

		x.share[,jj] <- x.gr[,jj]*(x[,jj]/mhat)
		rts <- rts + x.share[,jj]

	}

	## Boostrap standard errors for gradient, shares and RTS
	resid <- y-mhat
	boot.no <- array(NA,c(n,q1,B.se))
	boot.share <- array(NA,c(n,q,B.se))
	boot.rts <- matrix(0,n,B.se)

	for (jj in 1:B.se){

    		## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    		y.new <- mhat+resid.star

		thetahat.star <- llls(y.new,x,bw)

		mhat.star <- thetahat.star[,1]

		## Calculating the gradient, shares and RTS
		x.gr.star <- thetahat.star[,2:q1]
		x.share.star <- matrix(0,n,q)
		rts.star <- matrix(0,n,1)

		for (j in 1:q){

			x.share.star[,j] <- x.gr.star[,j]*(x[,j]/mhat.star)
			rts.star <- rts.star + x.share.star[,j]

		}

		boot.no[,1:q1,jj] <- thetahat.star
		boot.share[,1:q,jj] <- x.share.star
		boot.rts[,jj] <- rts.star
	}

	grad.se <- matrix(0,n,q1)
	share.se <- matrix(0,n,q)
	rts.se <- matrix(0,n,1)

	## Calculate Standard Errors
	for (j in 1:q1){ 
      		grad.se[,j] <- sapply(1:n,function(i){sd(boot.no[i,j,])})  
	} 
	for (j in 1:q){ 
      		share.se[,j] <- sapply(1:n,function(i){sd(boot.share[i,j,])})        
	} 
	rts.se <- sapply(1:n,function(i){sd(boot.rts[i,])}) 	

	## Print latex tables
	## Bandwidths
	ub <- numeric(q)
	linear <- numeric(q)

	for (jj in 1:q){

		ub[jj] <- 2*sd(x[,jj])
		linear[jj] <- ifelse(bw[jj] <= ub[jj], "No", "Yes")

	}

	m <- matrix(ncol=3, nrow=q+3)
	colnames(m) <- c("Bandwidth", "UB", "Linear")
	rownames(m) <- c(x.name,"","n","R^2")

	m[,1] <- c(round(bw, digits=2),"","","")
	m[,2] <- c(round(ub, digits=2),"",n,round(r2,digits=2))
	m[,3] <- c(linear,"","","")

	toLatex(m, digits=4)

	## Gradients
	## Mean and quartile estimates
	x.se <- grad.se[,2:q1]	

	x.g <- matrix(0,q,4)
	x.e <- matrix(0,q,4)

	for (jj in 1:q){

		x.g[jj,] <- c(mean(x.gr[,jj]), quantile(x.gr[,jj], 0.25), 
			quantile(x.gr[,jj], 0.50), quantile(x.gr[,jj], 0.75))
		x.e[jj,] <- c(x.se[,jj][which.min(abs(mean(x.gr[,jj])-x.gr[,jj]))], 
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.25)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.50)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.75)-x.gr[,jj]))])

	}

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(x.g[jj,],digits=4)
		m[2*jj,] <- round(x.e[jj,], digits=4)

	}

	toLatex(m, digits=4)

	## Shares and RTS
	## Mean and quartile estimates
	share.g <- matrix(0,q,4)
	share.e <- matrix(0,q,4)

	for (jj in 1:q){

		share.g[jj,] <- c(mean(x.share[,jj]), quantile(x.share[,jj], 0.25), 
			quantile(x.share[,jj], 0.50), quantile(x.share[,jj], 0.75))
		share.e[jj,] <- c(share.se[,jj][which.min(abs(mean(x.share[,jj])-x.share[,jj]))], 
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.25)-x.share[,jj]))],
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.50)-x.share[,jj]))],
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.75)-x.share[,jj]))])

	}

	rts.g <- matrix(0,1,4)
	rts.e <- matrix(0,1,4)

	rts.g <- c(mean(rts), quantile(rts, 0.25), 
		quantile(rts, 0.50), quantile(rts, 0.75))
	rts.e <- c(rts.se[which.min(abs(mean(rts)-rts))], 
		rts.se[which.min(abs(quantile(rts, 0.25)-rts))],
		rts.se[which.min(abs(quantile(rts, 0.50)-rts))],
		rts.se[which.min(abs(quantile(rts, 0.75)-rts))])

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q1)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rowname.holder <- c(rowname.holder,"rts","")

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(share.g[jj,],digits=4)
		m[2*jj,] <- round(share.e[jj,], digits=4)

	}

	m[(2*q1-1),] <- round(rts.g,digits=4)
	m[(2*q1),] <- round(rts.e,digits=4)

	toLatex(m, digits=4)

	####################################################################
	## LQLS - AICC
	####################################################################

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.optim <- bobyqa(bw.start,lqls.aicc, lower, upper, y=y, x=x)
 
 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.lqls.aicc <- bw.optim$par
	bw <- bw.lqls.aicc	

	bw <- c(0.6928440,0.3027284)	## currently cannot replicate this result

	## Estimation 
	thetahat <- lqls(y=y,x=x,bw)

	mhat <- thetahat[,1]
	r2 <- (cor(y,mhat))^2

	## Calculating the gradient, shares and RTS
	x.gr <- thetahat[,2:q1]
	x.share <- matrix(0,n,q)
	rts <- matrix(0,n,1)

	for (jj in 1:q){

		x.share[,jj] <- x.gr[,jj]*(x[,jj]/mhat)
		rts <- rts + x.share[,jj]

	}

	## Boostrap standard errors for gradient, shares and RTS
	resid <- y-mhat
	boot.no <- array(NA,c(n,q1,B.se))
	boot.share <- array(NA,c(n,q,B.se))
	boot.rts <- matrix(0,n,B.se)

	for (jj in 1:B.se){

    		## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    		y.new <- mhat+resid.star

		thetahat.star <- lqls(y.new,x,bw)

		mhat.star <- thetahat.star[,1]

		## Calculating the gradient, shares and RTS
		x.gr.star <- thetahat.star[,2:q1]
		x.share.star <- matrix(0,n,q)
		rts.star <- matrix(0,n,1)

		for (j in 1:q){

			x.share.star[,j] <- x.gr.star[,j]*(x[,j]/mhat.star)
			rts.star <- rts.star + x.share.star[,j]

		}

		boot.no[,1:q1,jj] <- thetahat.star[,1:q1]
		boot.share[,1:q,jj] <- x.share.star
		boot.rts[,jj] <- rts.star
	}

	grad.se <- matrix(0,n,q1)
	share.se <- matrix(0,n,q)
	rts.se <- matrix(0,n,1)

	## Calculate Standard Errors
	for (j in 1:q1){ 
      		grad.se[,j] <- sapply(1:n,function(i){sd(boot.no[i,j,])})  
	} 
	for (j in 1:q){ 
      		share.se[,j] <- sapply(1:n,function(i){sd(boot.share[i,j,])})        
	} 
	rts.se <- sapply(1:n,function(i){sd(boot.rts[i,])}) 
	
	## Print latex tables
	## Bandwidths
	ub <- numeric(q)
	relevant <- numeric(q)

	for (jj in 1:q){

		ub[jj] <- 2*sd(x[,jj])
		relevant[jj] <- ifelse(bw[jj] >= ub[jj], "Yes", "No")

	}

	m <- matrix(ncol=3, nrow=q+3)
	colnames(m) <- c("Bandwidth", "UB", "Quadratic")
	rownames(m) <- c(x.name,"","n","R^2")

	m[,1] <- c(round(bw, digits=2),"","","")
	m[,2] <- c(round(ub, digits=2),"",n,round(r2,digits=2))
	m[,3] <- c(relevant,"","","")

	toLatex(m, digits=4)

	## Gradients
	## Mean and quartile estimates
	x.se <- grad.se[,2:q1]	

	x.g <- matrix(0,q,4)
	x.e <- matrix(0,q,4)

	for (jj in 1:q){

		x.g[jj,] <- c(mean(x.gr[,jj]), quantile(x.gr[,jj], 0.25), 
			quantile(x.gr[,jj], 0.50), quantile(x.gr[,jj], 0.75))
		x.e[jj,] <- c(x.se[,jj][which.min(abs(mean(x.gr[,jj])-x.gr[,jj]))], 
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.25)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.50)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.75)-x.gr[,jj]))])

	}

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(x.g[jj,],digits=4)
		m[2*jj,] <- round(x.e[jj,], digits=4)

	}

	toLatex(m, digits=4)

	## Shares and RTS
	## Mean and quartile estimates
	share.g <- matrix(0,q,4)
	share.e <- matrix(0,q,4)

	for (jj in 1:q){

		share.g[jj,] <- c(mean(x.share[,jj]), quantile(x.share[,jj], 0.25), 
			quantile(x.share[,jj], 0.50), quantile(x.share[,jj], 0.75))
		share.e[jj,] <- c(share.se[,jj][which.min(abs(mean(x.share[,jj])-x.share[,jj]))], 
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.25)-x.share[,jj]))],
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.50)-x.share[,jj]))],
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.75)-x.share[,jj]))])

	}

	rts.g <- matrix(0,1,4)
	rts.e <- matrix(0,1,4)

	rts.g <- c(mean(rts), quantile(rts, 0.25), 
		quantile(rts, 0.50), quantile(rts, 0.75))
	rts.e <- c(rts.se[which.min(abs(mean(rts)-rts))], 
		rts.se[which.min(abs(quantile(rts, 0.25)-rts))],
		rts.se[which.min(abs(quantile(rts, 0.50)-rts))],
		rts.se[which.min(abs(quantile(rts, 0.75)-rts))])

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q1)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rowname.holder <- c(rowname.holder,"rts","")

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(share.g[jj,],digits=4)
		m[2*jj,] <- round(share.e[jj,], digits=4)

	}

	m[(2*q1-1),] <- round(rts.g,digits=4)
	m[(2*q1),] <- round(rts.e,digits=4)

	toLatex(m, digits=4)

	##################################################################

	## Table 5.4 - the other three kernels

	##################################################################

	## Kernel choice (epanechnikov, biweight, triweight, gaussian)
	kernel = "epanechnikov"

	## Calling the source code for Chapter 5
	source("sourcecode/chapter5.code.R")

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.optim <- bobyqa(bw.start,llls.lscv, lower, upper,y=y,x=x)

 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.llls.lscv.ep <- bw.optim$par
	bw <- bw.llls.lscv.ep

	## Estimation 
	thetahat <- llls(y=y,x=x,bw)

	mhat <- thetahat[,1]
	r2 <- (cor(y,mhat))^2

	## Calculating the gradient, shares and RTS
	x.gr <- thetahat[,2:q1]
	x.share <- matrix(0,n,q)
	rts <- matrix(0,n,1)

	for (jj in 1:q){

		x.share[,jj] <- x.gr[,jj]*(x[,jj]/mhat)
		rts <- rts + x.share[,jj]

	}

	## Boostrap standard errors for gradient, shares and RTS
	resid <- y-mhat
	boot.no <- array(NA,c(n,q1,B.se))
	boot.share <- array(NA,c(n,q,B.se))
	boot.rts <- matrix(0,n,B.se)

	for (jj in 1:B.se){

    		## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    		y.new <- mhat+resid.star

		thetahat.star <- llls(y.new,x,bw)

		mhat.star <- thetahat.star[,1]

		## Calculating the gradient, shares and RTS
		x.gr.star <- thetahat.star[,2:q1]
		x.share.star <- matrix(0,n,q)
		rts.star <- matrix(0,n,1)

		for (j in 1:q){

			x.share.star[,j] <- x.gr.star[,j]*(x[,j]/mhat.star)
			rts.star <- rts.star + x.share.star[,j]

		}

		boot.no[,1:q1,jj] <- thetahat.star
		boot.share[,1:q,jj] <- x.share.star
		boot.rts[,jj] <- rts.star
	}

	grad.se <- matrix(0,n,q1)
	share.se <- matrix(0,n,q)
	rts.se <- matrix(0,n,1)

	## Calculate Standard Errors
	for (j in 1:q1){ 
      		grad.se[,j] <- sapply(1:n,function(i){sd(boot.no[i,j,])})  
	} 
	for (j in 1:q){ 
      		share.se[,j] <- sapply(1:n,function(i){sd(boot.share[i,j,])})        
	} 
	rts.se <- sapply(1:n,function(i){sd(boot.rts[i,])}) 	

	## Print latex tables
	## Bandwidths
	ub <- numeric(q)
	linear <- numeric(q)

	for (jj in 1:q){

		ub[jj] <- 2*sd(x[,jj])
		linear[jj] <- ifelse(bw[jj] <= ub[jj], "No", "Yes")

	}

	m <- matrix(ncol=3, nrow=q+3)
	colnames(m) <- c("Bandwidth", "UB", "Linear")
	rownames(m) <- c(x.name,"","n","R^2")

	m[,1] <- c(round(bw, digits=2),"","","")
	m[,2] <- c(round(ub, digits=2),"",n,round(r2,digits=2))
	m[,3] <- c(linear,"","","")

	toLatex(m, digits=4)

	## Gradients
	## Mean and quartile estimates
	x.se <- grad.se[,2:q1]	

	x.g <- matrix(0,q,4)
	x.e <- matrix(0,q,4)

	for (jj in 1:q){

		x.g[jj,] <- c(mean(x.gr[,jj]), quantile(x.gr[,jj], 0.25), 
			quantile(x.gr[,jj], 0.50), quantile(x.gr[,jj], 0.75))
		x.e[jj,] <- c(x.se[,jj][which.min(abs(mean(x.gr[,jj])-x.gr[,jj]))], 
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.25)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.50)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.75)-x.gr[,jj]))])

	}

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(x.g[jj,],digits=4)
		m[2*jj,] <- round(x.e[jj,], digits=4)

	}

	toLatex(m, digits=4)

	## Kernel choice (epanechnikov, biweight, triweight, gaussian)
	kernel = "biweight"

	## Calling the source code for Chapter 5
	source("sourcecode/chapter5.code.R")

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.optim <- bobyqa(bw.start,llls.lscv, lower, upper,y=y,x=x)

 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.llls.lscv.ep <- bw.optim$par
	bw <- bw.llls.lscv.ep

	## Estimation 
	thetahat <- llls(y=y,x=x,bw)

	mhat <- thetahat[,1]
	r2 <- (cor(y,mhat))^2

	## Calculating the gradient, shares and RTS
	x.gr <- thetahat[,2:q1]
	x.share <- matrix(0,n,q)
	rts <- matrix(0,n,1)

	for (jj in 1:q){

		x.share[,jj] <- x.gr[,jj]*(x[,jj]/mhat)
		rts <- rts + x.share[,jj]

	}

	## Boostrap standard errors for gradient, shares and RTS
	resid <- y-mhat
	boot.no <- array(NA,c(n,q1,B.se))
	boot.share <- array(NA,c(n,q,B.se))
	boot.rts <- matrix(0,n,B.se)

	for (jj in 1:B.se){

    		## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    		y.new <- mhat+resid.star

		thetahat.star <- llls(y.new,x,bw)

		mhat.star <- thetahat.star[,1]

		## Calculating the gradient, shares and RTS
		x.gr.star <- thetahat.star[,2:q1]
		x.share.star <- matrix(0,n,q)
		rts.star <- matrix(0,n,1)

		for (j in 1:q){

			x.share.star[,j] <- x.gr.star[,j]*(x[,j]/mhat.star)
			rts.star <- rts.star + x.share.star[,j]

		}

		boot.no[,1:q1,jj] <- thetahat.star
		boot.share[,1:q,jj] <- x.share.star
		boot.rts[,jj] <- rts.star
	}

	grad.se <- matrix(0,n,q1)
	share.se <- matrix(0,n,q)
	rts.se <- matrix(0,n,1)

	## Calculate Standard Errors
	for (j in 1:q1){ 
      		grad.se[,j] <- sapply(1:n,function(i){sd(boot.no[i,j,])})  
	} 
	for (j in 1:q){ 
      		share.se[,j] <- sapply(1:n,function(i){sd(boot.share[i,j,])})        
	} 
	rts.se <- sapply(1:n,function(i){sd(boot.rts[i,])}) 	

	## Print latex tables
	## Bandwidths
	ub <- numeric(q)
	linear <- numeric(q)

	for (jj in 1:q){

		ub[jj] <- 2*sd(x[,jj])
		linear[jj] <- ifelse(bw[jj] <= ub[jj], "No", "Yes")

	}

	m <- matrix(ncol=3, nrow=q+3)
	colnames(m) <- c("Bandwidth", "UB", "Linear")
	rownames(m) <- c(x.name,"","n","R^2")

	m[,1] <- c(round(bw, digits=2),"","","")
	m[,2] <- c(round(ub, digits=2),"",n,round(r2,digits=2))
	m[,3] <- c(linear,"","","")

	toLatex(m, digits=4)

	## Gradients
	## Mean and quartile estimates
	x.se <- grad.se[,2:q1]	

	x.g <- matrix(0,q,4)
	x.e <- matrix(0,q,4)

	for (jj in 1:q){

		x.g[jj,] <- c(mean(x.gr[,jj]), quantile(x.gr[,jj], 0.25), 
			quantile(x.gr[,jj], 0.50), quantile(x.gr[,jj], 0.75))
		x.e[jj,] <- c(x.se[,jj][which.min(abs(mean(x.gr[,jj])-x.gr[,jj]))], 
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.25)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.50)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.75)-x.gr[,jj]))])

	}

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(x.g[jj,],digits=4)
		m[2*jj,] <- round(x.e[jj,], digits=4)

	}

	toLatex(m, digits=4)

	## Kernel choice (epanechnikov, biweight, triweight, gaussian)
	kernel = "triweight"

	## Calling the source code for Chapter 5
	source("sourcecode/chapter5.code.R")

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.optim <- bobyqa(bw.start,llls.lscv, lower, upper,y=y,x=x)

 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.llls.lscv.ep <- bw.optim$par
	bw <- bw.llls.lscv.ep

	## Estimation 
	thetahat <- llls(y=y,x=x,bw)

	mhat <- thetahat[,1]
	r2 <- (cor(y,mhat))^2

	## Calculating the gradient, shares and RTS
	x.gr <- thetahat[,2:q1]
	x.share <- matrix(0,n,q)
	rts <- matrix(0,n,1)

	for (jj in 1:q){

		x.share[,jj] <- x.gr[,jj]*(x[,jj]/mhat)
		rts <- rts + x.share[,jj]

	}

	## Boostrap standard errors for gradient, shares and RTS
	resid <- y-mhat
	boot.no <- array(NA,c(n,q1,B.se))
	boot.share <- array(NA,c(n,q,B.se))
	boot.rts <- matrix(0,n,B.se)

	for (jj in 1:B.se){

    		## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    		y.new <- mhat+resid.star

		thetahat.star <- llls(y.new,x,bw)

		mhat.star <- thetahat.star[,1]

		## Calculating the gradient, shares and RTS
		x.gr.star <- thetahat.star[,2:q1]
		x.share.star <- matrix(0,n,q)
		rts.star <- matrix(0,n,1)

		for (j in 1:q){

			x.share.star[,j] <- x.gr.star[,j]*(x[,j]/mhat.star)
			rts.star <- rts.star + x.share.star[,j]

		}

		boot.no[,1:q1,jj] <- thetahat.star
		boot.share[,1:q,jj] <- x.share.star
		boot.rts[,jj] <- rts.star
	}

	grad.se <- matrix(0,n,q1)
	share.se <- matrix(0,n,q)
	rts.se <- matrix(0,n,1)

	## Calculate Standard Errors
	for (j in 1:q1){ 
      		grad.se[,j] <- sapply(1:n,function(i){sd(boot.no[i,j,])})  
	} 
	for (j in 1:q){ 
      		share.se[,j] <- sapply(1:n,function(i){sd(boot.share[i,j,])})        
	} 
	rts.se <- sapply(1:n,function(i){sd(boot.rts[i,])}) 	

	## Print latex tables
	## Bandwidths
	ub <- numeric(q)
	linear <- numeric(q)

	for (jj in 1:q){

		ub[jj] <- 2*sd(x[,jj])
		linear[jj] <- ifelse(bw[jj] <= ub[jj], "No", "Yes")

	}

	m <- matrix(ncol=3, nrow=q+3)
	colnames(m) <- c("Bandwidth", "UB", "Linear")
	rownames(m) <- c(x.name,"","n","R^2")

	m[,1] <- c(round(bw, digits=2),"","","")
	m[,2] <- c(round(ub, digits=2),"",n,round(r2,digits=2))
	m[,3] <- c(linear,"","","")

	toLatex(m, digits=4)

	## Gradients
	## Mean and quartile estimates
	x.se <- grad.se[,2:q1]	

	x.g <- matrix(0,q,4)
	x.e <- matrix(0,q,4)

	for (jj in 1:q){

		x.g[jj,] <- c(mean(x.gr[,jj]), quantile(x.gr[,jj], 0.25), 
			quantile(x.gr[,jj], 0.50), quantile(x.gr[,jj], 0.75))
		x.e[jj,] <- c(x.se[,jj][which.min(abs(mean(x.gr[,jj])-x.gr[,jj]))], 
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.25)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.50)-x.gr[,jj]))],
			x.se[,jj][which.min(abs(quantile(x.gr[,jj], 0.75)-x.gr[,jj]))])

	}

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*q)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rownames(m) <- rowname.holder

	for (jj in 1:q){

		m[2*jj-1,] <- round(x.g[jj,],digits=4)
		m[2*jj,] <- round(x.e[jj,], digits=4)

	}

	toLatex(m, digits=4)









