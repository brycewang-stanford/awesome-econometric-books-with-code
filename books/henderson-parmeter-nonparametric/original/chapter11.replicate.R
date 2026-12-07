## Code to replicate the examples in Chapter 11 - Panel Data
## See the relevant source code in the file "chapter11.code.R"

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

	## Calling the source code
	source("sourcecode/chapter5.code.R")
	source("sourcecode/chapter6.code.R")
	source("sourcecode/chapter11.code.R")

	## Data
	dat <- read.csv("data/hp.data.csv", header=TRUE)
   	dat <- subset(dat, complete.cases(dat))
  	attach(dat)

	n.ind <- BLcode
	t.ind <- year

	y <- y/mean(y)
	k <- k/mean(k)
	h <- h/mean(h)

	x <- cbind(k,h)
	x.name <- dimnames(x)[[2]]

	detach(dat)

	## Dimensions of the data and other useful values
	nt <- length(y) 
	q <- ncol(x)
	q1 <- q+1

	ones <- rep(1,nt)
	ones1 <- rep(1,nt-1)

	firm <- unique(n.ind)
	n.firm <- length(firm)
	t.firm <- sapply(1:n.firm,function(i){length(which(n.ind==firm[i]))})

	B.se <- 399

	## Rule of Thumb for Initial bandwidths (normal reference)
	## Note that there is no theoretical foundation for the regression case
	bw.start <- numeric(q)

	for (j in 1:q){

		bw.start[j] <- 1.06*sd(x[,j])*nt^(-1/(4+q))

	}

	####################################################################
	## Pooled LCLS - LSCV
	####################################################################

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.optim <- bobyqa(bw.start,lcls.pooled.lscv,lower,upper,
						control = list(npt = 4*nt),
						y=y,x=x,
						n.ind=n.ind,t.ind=t.ind)
 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.lcls <- c(1.485494,1.040874)

	####################################################################
	## Pooled LLLS - LSCV
	####################################################################

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.optim <- bobyqa(bw.start,llls.pooled.lscv,lower,upper,
						control = list(npt = 4*nt),
						y=y,x=x,
						n.ind=n.ind,t.ind=t.ind)
 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.llls <- c(2.558526,1.838090)

	bw <- bw.optim$par  	
	bw <- bw.llls                             

	## Estimation 
	thetahat <- llls.pooled(y=y,x,h=bw,n.ind,t.ind)
	mhat <- thetahat$mhat
	mhat.llls <- mhat 				## to be used for Wang (2003) later 
	x.gr <- thetahat$betahat

	r2 <- (cor(y,mhat))^2

	## Calculating the gradient, shares and RTS
	x.share <- matrix(0,nt,q)
	rts <- matrix(0,nt,1)

	for (jj in 1:q){

		x.share[,jj] <- x.gr[,jj]*(x[,jj]/mhat)
		rts <- rts + x.share[,jj]

	}

	## storage to create Table 11.3 later
	sh.k.matrix <- numeric(nt)
	sh.h.matrix <- numeric(nt)
	rts.matrix <- numeric(nt)

	sh.k.matrix <- cbind(sh.k.matrix,x.share[,1])
	sh.h.matrix <- cbind(sh.h.matrix,x.share[,2])
	rts.matrix <- cbind(rts.matrix,rts)

	## Boostrap standard errors for gradient, shares and RTS
	resid <- y-mhat
	resid.llls <- resid #save this for LLWLS later
	boot.no <- array(NA,c(nt,q1,B.se))
	boot.share <- array(NA,c(nt,q,B.se))
	boot.rts <- matrix(0,nt,B.se)

	for (jj in 1:B.se){

    		## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    		y.new <- mhat+resid.star

		thetahat.star <- llls.pooled(y=y.new,x,h=bw,n.ind,t.ind)

		mhat.star <- thetahat.star$mhat
		x.gr.star <- thetahat.star$betahat

		## Calculating the gradient, shares and RTS
		x.share.star <- matrix(0,nt,q)
		rts.star <- matrix(0,nt,1)

		for (j in 1:q){

			x.share.star[,j] <- x.gr.star[,j]*(x[,j]/mhat.star)
			rts.star <- rts.star + x.share.star[,j]

		}

		boot.no[,1:q1,jj] <- cbind(mhat.star,x.gr.star)
		boot.share[,1:q,jj] <- x.share.star
		boot.rts[,jj] <- rts.star
	}

	grad.se <- matrix(0,nt,q1)
	share.se <- matrix(0,nt,q)
	rts.se <- matrix(0,nt,1)

	## Calculate Standard Errors
	for (j in 1:q1){ 
      		grad.se[,j] <- sapply(1:nt,function(i){sd(boot.no[i,j,])})  
	} 
	for (j in 1:q){ 
      		share.se[,j] <- sapply(1:nt,function(i){sd(boot.share[i,j,])})        
	} 
	rts.se <- sapply(1:nt,function(i){sd(boot.rts[i,])}) 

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

	## Beginning Table 11.3
	mm.table <- matrix(ncol=3,nrow=10)
	colnames(mm.table) <- c("elasticity(K)","elasticity(HL)","RTS")
	mm.table[1,] <- c(share.g[,3],rts.g[3])
	mm.table[2,] <- c(share.e[,3],rts.e[3])

	####################################################################
	## Random Effects - LLWLS
	####################################################################

	## Omega matrix from the LLLS estimates
	## Baltagi matrices
	pee <- matrix(0,nrow=nt,ncol=nt)
	que <- matrix(0,nrow=nt,ncol=nt)
		
	for (jj in 1:n.firm){

 		xl <- sum(t.firm[1:jj]) - t.firm[jj] + 1
		xu <- sum(t.firm[1:jj])

		pee[(xl:xu),(xl:xu)] <- matrix(1/t.firm[jj],nrow=t.firm[jj],ncol=t.firm[jj])
		que[(xl:xu),(xl:xu)] <- diag(1,t.firm[jj])-matrix(1/t.firm[jj],
															nrow=t.firm[jj],
															ncol=t.firm[jj])

	}

	sig1.sq <- solve(sum(diag(pee)))%*%(t(resid.llls)%*%pee%*%resid.llls)
	sigv.sq <- solve(sum(diag(que)))%*%(t(resid.llls)%*%que%*%resid.llls)

	sig1.sq <- solve(sum(diag(pee)))%*%(t(resid.llls)%*%pee%*%resid.llls)
	sigv.sq <- solve(sum(diag(que)))%*%(t(resid.llls)%*%que%*%resid.llls)

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.optim <- bobyqa(bw.start,llwls.lscv,lower,upper,
						control = list(npt = 4*nt),
						y=y,x=x,
						n.ind=n.ind,t.ind=t.ind,
						sig1.sq=sig1.sq,
						sigv.sq=sigv.sq)
 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.llwls <- c(2.859619,3.456200)

	bw <- bw.optim$par 
	bw <- bw.llwls                               

	## Estimation 
	thetahat <- llwls(y=y,x=x,h=bw,
						n.ind=n.ind,t.ind=t.ind,
						sig1.sq=sig1.sq,
						sigv.sq=sigv.sq)

	mhat <- thetahat$mhat
	x.gr <- thetahat$betahat

	r2 <- (cor(y,mhat))^2

	## Calculating the gradient, shares and RTS
	x.share <- matrix(0,nt,q)
	rts <- matrix(0,nt,1)

	for (jj in 1:q){

		x.share[,jj] <- x.gr[,jj]*(x[,jj]/mhat)
		rts <- rts + x.share[,jj]

	}

	sh.k.matrix <- cbind(sh.k.matrix,x.share[,1])
	sh.h.matrix <- cbind(sh.h.matrix,x.share[,2])
	rts.matrix <- cbind(rts.matrix,rts)

	## Boostrap standard errors for gradient, shares and RTS
	resid <- y-mhat
	boot.no <- array(NA,c(nt,q1,B.se))
	boot.share <- array(NA,c(nt,q,B.se))
	boot.rts <- matrix(0,nt,B.se)

	for (jj in 1:B.se){

    		## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    		y.new <- mhat+resid.star

		thetahat.star <- llwls(y=y.new,x=x,h=bw,
								n.ind=n.ind,t.ind=t.ind,
								sig1.sq=sig1.sq,
								sigv.sq=sigv.sq)

		mhat.star <- thetahat.star$mhat
		x.gr.star <- thetahat.star$betahat

		## Calculating the gradient, shares and RTS
		x.share.star <- matrix(0,nt,q)
		rts.star <- matrix(0,nt,1)

		for (j in 1:q){

			x.share.star[,j] <- x.gr.star[,j]*(x[,j]/mhat.star)
			rts.star <- rts.star + x.share.star[,j]

		}

		boot.no[,1:q1,jj] <- cbind(mhat.star,x.gr.star)
		boot.share[,1:q,jj] <- x.share.star
		boot.rts[,jj] <- rts.star
	}

	grad.se <- matrix(0,nt,q1)
	share.se <- matrix(0,nt,q)
	rts.se <- matrix(0,nt,1)

	## Calculate Standard Errors
	for (j in 1:q1){ 
      		grad.se[,j] <- sapply(1:nt,function(i){sd(boot.no[i,j,])})  
	} 
	for (j in 1:q){ 
      		share.se[,j] <- sapply(1:nt,function(i){sd(boot.share[i,j,])})        
	} 
	rts.se <- sapply(1:nt,function(i){sd(boot.rts[i,])}) 

	## Shares and RTS
	## Mean and quartile estimates
	share.g <- matrix(0,q,4)
	share.e <- matrix(0,q,4)

	for (jj in 1:q){

		share.g[jj,] <- c(mean(x.share[,jj]), quantile(x.share[,jj], 0.25),
											  quantile(x.share[,jj], 0.50), 
											  quantile(x.share[,jj], 0.75))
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

	mm.table[3,] <- c(share.g[,3],rts.g[3])
	mm.table[4,] <- c(share.e[,3],rts.e[3])

	####################################################################
	## Random Effects - Wang (2003)
	####################################################################

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.optim <- bobyqa(bw.start,wang.lscv,lower,upper,
						control = list(npt = 4*nt),
						y=y,x=x,
						m.initial=mhat.llls,
						n.ind=n.ind,t.ind=t.ind,
						sig1.sq=sig1.sq,
						sigv.sq=sigv.sq)
 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.wang <- c(0.7470038,1.3282803)

	bw <- bw.optim$par
	bw <- bw.wang	                                

	## Estimation 
	thetahat <- wang(y=y,x=x,h=bw,
						m.initial=mhat.llls,
						n.ind=n.ind,t.ind=t.ind,
						sig1.sq=sig1.sq,
						sigv.sq=sigv.sq)

	mhat <- thetahat$mhat
	x.gr <- thetahat$betahat

	r2 <- (cor(y,mhat))^2

	## Calculating the gradient, shares and RTS
	x.share <- matrix(0,nt,q)
	rts <- matrix(0,nt,1)

	for (jj in 1:q){

		x.share[,jj] <- x.gr[,jj]*(x[,jj]/mhat)
		rts <- rts + x.share[,jj]

	}

	sh.k.matrix <- cbind(sh.k.matrix,x.share[,1])
	sh.h.matrix <- cbind(sh.h.matrix,x.share[,2])
	rts.matrix <- cbind(rts.matrix,rts)

	## Boostrap standard errors for gradient, shares and RTS
	resid <- y-mhat
	boot.no <- array(NA,c(nt,q1,B.se))
	boot.share <- array(NA,c(nt,q,B.se))
	boot.rts <- matrix(0,nt,B.se)

	for (jj in 1:B.se){

    		## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    		y.new <- mhat+resid.star

		thetahat.star <- wang(y=y.new,x=x,h=bw,
								m.initial=mhat.llls,
								n.ind=n.ind,t.ind=t.ind,
								sig1.sq=sig1.sq,
								sigv.sq=sigv.sq)

		mhat.star <- thetahat.star$mhat
		x.gr.star <- thetahat.star$betahat

		## Calculating the gradient, shares and RTS
		x.share.star <- matrix(0,nt,q)
		rts.star <- matrix(0,nt,1)

		for (j in 1:q){

			x.share.star[,j] <- x.gr.star[,j]*(x[,j]/mhat.star)
			rts.star <- rts.star + x.share.star[,j]

		}

		boot.no[,1:q1,jj] <- cbind(mhat.star,x.gr.star)
		boot.share[,1:q,jj] <- x.share.star
		boot.rts[,jj] <- rts.star
	}

	grad.se <- matrix(0,nt,q1)
	share.se <- matrix(0,nt,q)
	rts.se <- matrix(0,nt,1)

	## Calculate Standard Errors
	for (j in 1:q1){ 
      		grad.se[,j] <- sapply(1:nt,function(i){sd(boot.no[i,j,])})  
	} 
	for (j in 1:q){ 
      		share.se[,j] <- sapply(1:nt,function(i){sd(boot.share[i,j,])})        
	} 
	rts.se <- sapply(1:nt,function(i){sd(boot.rts[i,])}) 
	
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

	mm.table[5,] <- c(share.g[,3],rts.g[3])
	mm.table[6,] <- c(share.e[,2],rts.e[2])

	####################################################################
	## Fixed Effects - Henderson, Carroll and Li (2008)
	####################################################################

	## Initial estimate for HCL (2008)
	## Polynomial estimator which eliminates fixed effects
	xx.temp <- matrix(0,nrow=nt,ncol=q*4)	
	xx.eval <- matrix(0,nrow=nt,ncol=q*4)
	yy <- matrix(0,nrow=nt,ncol=1)
	mm <- matrix(0,nrow=nt,ncol=1)

	for (j in 1:n.firm){

 		xl <- sum(t.firm[1:j]) - t.firm[j] + 1
		xu <- sum(t.firm[1:j])

		for (jj in 1:q){

			xx.temp[(xl:xu),((jj-1)*4+1):(jj*4)] <- cbind((x[(xl:xu),jj] - x[xl,jj]),
 										(x[(xl:xu),jj]^2 - x[xl,jj]^2),
										(x[(xl:xu),jj]^3 - x[xl,jj]^3),
										(x[(xl:xu),jj]^4 - x[xl,jj]^4))

			xx.eval[(xl:xu),((jj-1)*4+1):(jj*4)] <- cbind(x[(xl:xu),jj],x[(xl:xu),jj]^2,
										x[(xl:xu),jj]^3,x[(xl:xu),jj]^4)

		}

		yy[(xl:xu)] <- y[(xl:xu)] - y[xl]

	}

	bxx <- solve(t(xx.temp)%*%xx.temp)%*%(t(xx.temp)%*%yy)
	m.poly.initial <- xx.eval%*%bxx

	## Calculating sigv
	for (j in 1:n.firm){

 		xl <- sum(t.firm[1:j]) - t.firm[j] + 1
		xu <- sum(t.firm[1:j])

		mm[(xl:xu)] <- m.poly.initial[(xl:xu)] - m.poly.initial[xl]

	}
	
	sigv.sq <- (sum((yy-mm)^2))/(2*nt-2*n.firm)

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 5*sd(x)
	bw.optim <- bobyqa(bw.start,npfe.lscv,lower,upper,
						control = list(npt = 4*nt),
						y=y,x=x,
						m.initial=m.poly.initial,
						n.ind=n.ind,t.ind=t.ind,
						sigv.sq=sigv.sq)
 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw.npfe <- c(1.697782,1.201740)

	bw <- bw.optim$par	
	bw <- bw.npfe                                

	## Estimation 
	thetahat <- npfe(y=y,x=x,h=bw,
						m.initial=m.poly.initial,
						n.ind=n.ind,t.ind=t.ind,
						sigv.sq=sigv.sq)

	mhat <- thetahat$mhat
	x.gr <- thetahat$betahat

	r2 <- (cor(y,mhat))^2

	## Calculating the gradient, shares and RTS
	x.share <- matrix(0,nt,q)
	rts <- matrix(0,nt,1)

	for (jj in 1:q){

		x.share[,jj] <- x.gr[,jj]*(x[,jj]/mhat)
		rts <- rts + x.share[,jj]

	}

	sh.k.matrix <- cbind(sh.k.matrix,x.share[,1])
	sh.h.matrix <- cbind(sh.h.matrix,x.share[,2])
	rts.matrix <- cbind(rts.matrix,rts)

	## Boostrap standard errors for gradient, shares and RTS
	resid <- y-mhat
	boot.no <- array(NA,c(nt,q1,B.se))
	boot.share <- array(NA,c(nt,q,B.se))
	boot.rts <- matrix(0,nt,B.se)

	for (jj in 1:B.se){

    	## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    		y.new <- mhat+resid.star

		thetahat.star <- npfe(y=y.new,x=x,h=bw,
								m.initial=m.poly.initial,
								n.ind=n.ind,t.ind=t.ind,
								sigv.sq=sigv.sq)

		mhat.star <- thetahat.star$mhat
		x.gr.star <- thetahat.star$betahat

		## Calculating the gradient, shares and RTS
		x.share.star <- matrix(0,nt,q)
		rts.star <- matrix(0,nt,1)

		for (j in 1:q){

			x.share.star[,j] <- x.gr.star[,j]*(x[,j]/mhat.star)
			rts.star <- rts.star + x.share.star[,j]

		}

		boot.no[,1:q1,jj] <- cbind(mhat.star,x.gr.star)
		boot.share[,1:q,jj] <- x.share.star
		boot.rts[,jj] <- rts.star
	}

	grad.se <- matrix(0,nt,q1)
	share.se <- matrix(0,nt,q)
	rts.se <- matrix(0,nt,1)

	## Calculate Standard Errors
	for (j in 1:q1){ 
      		grad.se[,j] <- sapply(1:nt,function(i){sd(boot.no[i,j,])})  
	} 
	for (j in 1:q){ 
      		share.se[,j] <- sapply(1:nt,function(i){sd(boot.share[i,j,])})        
	} 
	rts.se <- sapply(1:nt,function(i){sd(boot.rts[i,])}) 

	## Shares and RTS
	## Mean and quartile estimates
	share.g <- matrix(0,q,4)
	share.e <- matrix(0,q,4)

	for (jj in 1:q){

		share.g[jj,] <- c(mean(x.share[,jj]), quantile(x.share[,jj], 0.25),
												quantile(x.share[,jj], 0.50), 
												quantile(x.share[,jj], 0.75))
		share.e[jj,] <- c(share.se[,jj][which.min(abs(mean(x.share[,jj])-x.share[,jj]))], 
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.25)-x.share[,jj]))],
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.50)-x.share[,jj]))],
			share.se[,jj][which.min(abs(quantile(x.share[,jj], 0.75)-x.share[,jj]))])

	}

	rts.g <- matrix(0,1,4)
	rts.e <- matrix(0,1,4)

	rts.g <- c(mean(rts), quantile(rts, 0.25), 
							quantile(rts, 0.50), 
							quantile(rts, 0.75))
	rts.e <- c(rts.se[which.min(abs(mean(rts)-rts))], 
		rts.se[which.min(abs(quantile(rts, 0.25)-rts))],
		rts.se[which.min(abs(quantile(rts, 0.50)-rts))],
		rts.se[which.min(abs(quantile(rts, 0.75)-rts))])

	mm.table[7,] <- c(share.g[,3],rts.g[3])
	mm.table[8,] <- c(share.e[,2],rts.e[2])

	###################################################################

	## Testing (p-values and test stats found in section 11.9.3 can be obtained here)

	###################################################################

	## Testing for poolability -- Baltagi, Hidalgo and Li (1996)
	bw.lcls <- c(1.485494,1.040874)
	bhl.test.result <- bhl.test(y=y,x=x,bw=bw.lcls,n.ind=n.ind,t.ind=t.ind,nb=399)
	bhl.test.result$p.value.norm

	## Functional form test -- versus generalized quadratic
	bw.npfe <- c(1.697782,1.201740)
	x.gq <- cbind(x[,1],x[,2],(x[,1]^2),(x[,2]^2),(x[,1]*x[,2]))
	np.ff.test <- np.ff.ls(y=y,x=x,x.p=x.gq,bw=bw.npfe,n.ind=n.ind,t.ind=t.ind,nb=399)
	np.ff.test$tstat
	np.ff.test$p.value

	## NP Hausman test
	np.hausman <- nphtest(y=y,x=x,h=bw.npfe,n.ind=n.ind,t.ind=t.ind,nb=399)
	np.hausman$p.value

	####################################################################
	## Fixed Effects - Li and Racine (2004) LLLS
	####################################################################

	## re-defining the data
	dat <- read.csv("data/hp.data.csv", header=TRUE)
   	dat <- subset(dat, complete.cases(dat))
  	attach(dat)
  	
  	n.ind <- BLcode
	t.ind <- year
  	
	y <- y/mean(y)
	k <- k/mean(k)
	h <- h/mean(h)
	x <- cbind(k,h,n.ind,t.ind)
	x.name <- dimnames(x)[[2]]

	detach(dat)

	## Dimension of the data 
	nt <- length(y) 
	n <- nt
	
	## Data type - 0 (continuous), 1 (unordered), 2 (ordered)
	data.type <- c(0,0,1,2)

	## Amount of each data type
	qc <- length(subset(data.type,data.type==0))
	qu <- length(subset(data.type,data.type==1))
	qo <- length(subset(data.type,data.type==2))

	q <- qc + qu + qo
	q1 <- q + 1
	qc1 <- qc + 1

	ones <- rep(1,nt)
	ones1 <- rep(1,nt-1)

	B.se <- 399

	## Rule of Thumb for Initial bandwidths (normal reference)
	## Note that there is no theoretical foundation for the regression case
	## Setting discrete bandwidths equal to 1/2
	bw.start <- rep(0.5,q)

	for (j in 1:q){

		if(data.type[j]==0){
			bw.start[j] <- 1.06*sd(x[,j])*nt^(-1/(4+qc))
		}

	}

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- rep(1,q)

	for (j in 1:q){ 
		if(data.type[j]==0){
			upper[j] <- 5*sd(x[,j])
		}
	}

	bw.optim <- bobyqa(bw.start,llls.panel.discrete.lscv,
						lower,upper,
						control=list(npt = 4*nt),
						y=y,x=x,
						data.type=data.type,
						n.ind=n.ind,t.ind=t.ind)
 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr
	
	bw.llls.lscv <- c(1.476546,1.294039,0.104090,0.834048)

	bw <- bw.optim$par
	bw <- bw.llls.lscv                                

	## Estimation 
	llls.lscv.est <- llls.panel.discrete(y=y,
							x=x,h=bw,
							data.type=data.type,
							n.ind=n.ind,t.ind=t.ind)

	mhat <- llls.lscv.est$fitted
	thetahat <- llls.lscv.est$gradient
	thetahat <- cbind(mhat,thetahat)

	r2 <- (cor(y,mhat))^2

	## Calculating the gradient, shares and RTS
	x.gr <- thetahat[,2:q1]
	x.share <- matrix(0,n,qc)
	rts <- matrix(0,n,1)

	jj <- 1 

	for (j in 1:q){

		if(data.type[j]==0){

			x.share[,jj] <- x.gr[,j]*(x[,j]/mhat)
			rts <- rts + x.share[,jj]

			jj <- jj + 1

		}

	}

	sh.k.matrix <- cbind(sh.k.matrix,x.share[,1])
	sh.h.matrix <- cbind(sh.h.matrix,x.share[,2])
	rts.matrix <- cbind(rts.matrix,rts)

	## Boostrap standard errors for gradient, shares and RTS
	resid <- y-mhat
	boot.no <- array(NA,c(n,q1,B.se))
	boot.share <- array(NA,c(n,qc,B.se))
	boot.rts <- matrix(0,n,B.se)

	for (jj in 1:B.se){

    		## Wild bootstrap
		unif <- runif(length(resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    		y.new <- mhat+resid.star

		llls.lscv.est.star <- llls.panel.discrete(y=y.new,x=x,h=bw,data.type=data.type,n.ind=n.ind,t.ind=t.ind)
		mhat.star <- llls.lscv.est.star$fitted
		thetahat.star <- llls.lscv.est.star$gradient
		thetahat.star <- cbind(mhat,thetahat.star)

		## Calculating the gradient, shares and RTS
		x.gr.star <- thetahat.star[,2:q1]
		x.share.star <- matrix(0,n,qc)
		rts.star <- matrix(0,n,1)

		jjj <- 1

		for (j in 1:q){

			if(data.type[j]==0){

				x.share.star[,jjj] <- x.gr.star[,j]*(x[,j]/mhat.star)
				rts.star <- rts.star + x.share.star[,jjj]

				jjj <- jjj + 1

			}

		}

		boot.no[,1:q1,jj] <- thetahat.star
		boot.share[,1:qc,jj] <- x.share.star
		boot.rts[,jj] <- rts.star
	}

	grad.se <- matrix(0,n,q1)
	share.se <- matrix(0,n,qc)
	rts.se <- matrix(0,n,1)

	## Calculate Standard Errors
	for (j in 1:q1){ 
      		grad.se[,j] <- sapply(1:n,function(i){sd(boot.no[i,j,])})  
	} 
	for (j in 1:qc){ 
      		share.se[,j] <- sapply(1:n,function(i){sd(boot.share[i,j,])})        
	} 
	rts.se <- sapply(1:n,function(i){sd(boot.rts[i,])}) 
 	
	## Shares and RTS
	## Mean and quartile estimates
	share.g <- matrix(0,qc,4)
	share.e <- matrix(0,qc,4)

	for (jj in 1:qc){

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

	mm.table[9,] <- c(share.g[,3],rts.g[3])
	mm.table[10,] <- c(share.e[,3],rts.e[3])

	## Table 11.1
	bw.lcls
	bw.llls

	## Table 11.2
	bw.llls.lscv

	## Table 11.3
	toLatex(mm.table,digits=4)





