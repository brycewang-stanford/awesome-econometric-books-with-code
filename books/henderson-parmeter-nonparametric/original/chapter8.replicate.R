## Code to replicate the examples in Chapter 8 - Mixed Data Regression
## See the relevant source code in the file "chapter8.code.R"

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

	## Calling the sourse code for Chapter 8
	source("sourcecode/chapter8.code.R")

	## Data
	dat <- read.csv("data/hp.data.csv", header=TRUE)
   	dat <- subset(dat, complete.cases(dat))
  	attach(dat)

	x <- data.frame(k,h,region,year)
	x.name <- dimnames(x)[[2]]

	## Data type - 0 (continious), 1 (unordered), 2 (ordered)
	data.type <- c(0,0,1,2)

	## Amount of each data type
	qc <- length(subset(data.type,data.type==0))
	qu <- length(subset(data.type,data.type==1))
	qo <- length(subset(data.type,data.type==2))

	## Dimensions of the data and other useful values
	n <- length(y)
	ones <- rep(1,n)
	ones1 <- rep(1,n-1)

	q <- qc + qu + qo
	q1 <- q + 1
	qc1 <- qc + 1
	qxc <- 2*qc + (factorial(qc)/(factorial(2)*factorial(qc-2)))
	qxc1 <- qxc + 1

	B.se <- 399

	## Scaling the data
	y <- y/mean(y)

	for (j in 1:q){ 

		if(data.type[j]==0){
	      	x[,j] <- x[,j]/mean(x[,j]) 
		}      
  
	} 

	## Rule of Thumb for Initial bandwidths (normal reference)
	## Note that there is no theoretical foundation for the regression case
	## Setting discrete bandwidths equal to 1/2
	bw.start <- rep(0.5,q)

	for (j in 1:q){

		if(data.type[j]==0){
			bw.start[j] <- 1.06*sd(x[,j])*n^(-1/(4+qc))
		}

	}

	####################################################################

	## Parametric estimation - GQ

	####################################################################

	## Dummy variables for region and year
	d.r.2 <- ifelse(region==2,1,0)
	d.r.3 <- ifelse(region==3,1,0)
	d.r.4 <- ifelse(region==4,1,0)
	d.r.5 <- ifelse(region==5,1,0)
	d.r.6 <- ifelse(region==6,1,0)
	d.r.7 <- ifelse(region==7,1,0)

	d.r <- cbind(d.r.2,d.r.3,d.r.4,d.r.5,d.r.6,d.r.7)

	d.y.2 <- ifelse(year==1955,1,0)
	d.y.3 <- ifelse(year==1960,1,0)
	d.y.4 <- ifelse(year==1965,1,0)
	d.y.5 <- ifelse(year==1970,1,0)
	d.y.6 <- ifelse(year==1975,1,0)
	d.y.7 <- ifelse(year==1980,1,0)
	d.y.8 <- ifelse(year==1985,1,0)
	d.y.9 <- ifelse(year==1990,1,0)
	d.y.10 <- ifelse(year==1995,1,0)
	d.y.11 <- ifelse(year==2000,1,0)
	d.y.12 <- ifelse(year==2005,1,0)

	d.y <- cbind(d.y.2,d.y.3,d.y.4,d.y.5,d.y.6,d.y.7,d.y.8,d.y.9,d.y.10,d.y.11,d.y.12)

	## Generalized quadratic
	x.gq <- cbind(x[,1],x[,2],(x[,1]^2),(x[,2]^2),(x[,1]*x[,2]),d.r,d.y)
	gq.est <- lm(y~x.gq)
	gq.coef <- coef(gq.est)
	gq.fitted <- fitted(gq.est)
	gq.resid <- residuals(gq.est)
	gq.r2 <- (cor(y,gq.fitted))^2
	gq.share.k <- (gq.coef[2]+2*gq.coef[4]*x[,1]+gq.coef[6]*x[,2])*(x[,1]/gq.fitted)
	gq.share.h <- (gq.coef[3]+2*gq.coef[5]*x[,2]+gq.coef[6]*x[,1])*(x[,2]/gq.fitted)
	gq.rts <- gq.share.k+gq.share.h

	boot.gq.share.k <- matrix(0,n,B.se)
	boot.gq.share.h <- matrix(0,n,B.se)
	boot.gq.rts <- matrix(0,n,B.se)

	for (jj in 1:B.se){

    	## Wild bootstrap
		unif <- runif(length(gq.resid),0,1)

		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2

		gq.resid.star <- ifelse(unif <= prob.a, a*gq.resid, b*gq.resid)
    		gq.y.new <- gq.fitted + gq.resid.star

		## GQ
		gq.est <- lm(gq.y.new~x.gq)
		gq.coef <- coef(gq.est)
		gq.fitted.boot <- fitted(gq.est)
		gq.share.k.boot <- (gq.coef[2]+2*gq.coef[4]*x[,1]+gq.coef[6]*x[,2])*(x[,1]/gq.fitted.boot)
		gq.share.h.boot <- (gq.coef[3]+2*gq.coef[5]*x[,2]+gq.coef[6]*x[,1])*(x[,2]/gq.fitted.boot)
		gq.rts.boot <- gq.share.k.boot+gq.share.h.boot

		# inputting the results
		boot.gq.share.k[,jj] <- gq.share.k.boot
		boot.gq.share.h[,jj] <- gq.share.h.boot
		boot.gq.rts[,jj] <- gq.rts.boot

	}

	## Calculate Standard Errors
	gq.share.k.se <- sapply(1:n,function(i){sd(boot.gq.share.k[i,])})
	gq.share.h.se <- sapply(1:n,function(i){sd(boot.gq.share.h[i,])})
	gq.rts.se <- sapply(1:n,function(i){sd(boot.gq.rts[i,])})

	## Mean and quartile estimates
	## GQ
	x.gr <- cbind(gq.share.k,gq.share.h,gq.rts)
	x.se <- cbind(gq.share.k.se,gq.share.h.se,gq.rts.se)

	####################################################################
	
	## LCLS - LSCV (Give Table name or Figure name where relevant)

	####################################################################

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- rep(1,q)
	for (j in 1:q){ 
		if(data.type[j]==0){
			upper[j] <- 5*apply(x[j],2,sd)
		}
	}

	bw.optim <- bobyqa(bw.start,lcls.lscv.discrete,lower,upper,control = list(npt = 4*n),y=y,x=x,data.type=data.type)
 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr	

	bw <- bw.optim$par
	bw.lcls.lscv <- bw                              

	## Estimation 
	lcls.lscv.est <- lcls.discrete(y,x,data.type,bw)

	## Scaling the data back up
	mhat <- lcls.lscv.est$fitted
	thetahat <- lcls.lscv.est$gradient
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

		lcls.lscv.est.star <- lcls.discrete(y.new,x,data.type,bw)
		mhat.star <- lcls.lscv.est.star$fitted
		thetahat.star <- lcls.lscv.est.star$gradient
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

	## Create a latex table of partial effects and s.e.'s
	m <- matrix(ncol=4, nrow=2*qc1)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:qc){

		rowname.holder <- c(rowname.holder, x.name[jj], "")
	
	}

	rowname.holder <- c(rowname.holder,"rts","")

	rownames(m) <- rowname.holder

	for (jj in 1:qc){

		m[2*jj-1,] <- round(share.g[jj,],digits=4)
		m[2*jj,] <- round(share.e[jj,], digits=4)

	}

	m[(2*qc1-1),] <- round(rts.g,digits=4)
	m[(2*qc1),] <- round(rts.e,digits=4)

	toLatex(m, digits=4)

	####################################################################
	
	## LLLS - LSCV 

	####################################################################

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- rep(1,q)

	for (j in 1:q){ 
		if(data.type[j]==0){
			upper[j] <- 5*apply(x[j],2,sd)
		}
	}

	bw.optim <- bobyqa(bw.start,llls.lscv.discrete, lower, upper, control = list(npt = 4*n), y=y,x=x,data.type=data.type)
 	bw.optim$par
 	bw.optim$fval
 	bw.optim$feval
	bw.optim$ierr

	bw <- bw.optim$par	
	bw.llls.lscv <- bw     

	bw <- c(1.7039,1.3020,0.0141,0.8449)                           

	## Estimation 
	llls.lscv.est <- llls.discrete(y,x,data.type,bw)

	## Scaling the data back up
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

		llls.lscv.est.star <- llls.discrete(y.new,x,data.type,bw)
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

	## Percentage positive (or negative) and significant (or insignificant)
	per.pos <- matrix(0,q,2)
	per.pos.sig <- matrix(0,q,2)

	for (jj in 1:q){

		per.pos[jj,1] <- (1/n)*sum(ifelse(x.gr[,jj]>0,1,0))
		per.pos[jj,2] <- (1/n)*sum(ifelse(x.gr[,jj]<0,1,0))

		per.pos.sig[jj,1] <- (1/n)*sum(ifelse(x.gr[,jj]-2*x.se[,jj]>0,1,0))
		per.pos.sig[jj,2] <- (1/n)*sum(ifelse(x.gr[,jj]+2*x.se[,jj]<0,1,0))

	}

	## Create a latex table of partial effects and s.e.'s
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

	## Create a latex table of shares and s.e.'s
	m <- matrix(ncol=4, nrow=2*qc1)
	colnames(m) <- c("mean", "q1", "q2", "q3")

	rowname.holder <- c(x.name[1], "")

	for (jj in 2:q){

		if(data.type[jj]==0){

			rowname.holder <- c(rowname.holder, x.name[jj], "")

		}	

	}

	rowname.holder <- c(rowname.holder,"rts","")

	rownames(m) <- rowname.holder

	for (jj in 1:qc){

		m[2*jj-1,] <- round(share.g[jj,],digits=4)
		m[2*jj,] <- round(share.e[jj,], digits=4)

	}

	m[(2*qc1-1),] <- round(rts.g,digits=4)
	m[(2*qc1),] <- round(rts.e,digits=4)

	toLatex(m, digits=4)

	####################################################################
	
	## Testing 

	####################################################################

	## Hsiao, Li and Racine (2007)
	## Test for correct functional form (using GQ as null - w/ region and yar dummies)
	hlr.gq.lscv <- hlr.ls(y=y,x=x,data.type=data.type,x.p=x.gq,bw=bw.lcls.lscv,nb=B.se)

	## Test for continious omitted variables (K and HL)
	## Similar to Lavergne and Vuong (2000), see Gu, Li and Liu
	bw.lcls.lscv.k <- 0.6971227
	bw.lcls.lscv.h <- 1.821857

	lv.discrete.lscv.h <- lv.discrete(y=y,x=x,w=x[,1],data.type.x=data.type,data.type.w=c(0),bw.x=bw.lcls.lscv,bw.w=bw.lcls.lscv.k,nb=B.se)
	lv.discrete.lscv.k <- lv.discrete(y=y,x=x,w=x[,2],data.type.x=data.type,data.type.w=c(0),bw.x=bw.lcls.lscv,bw.w=bw.lcls.lscv.h,nb=B.se)

	## Test for discrete omitted variables (region and year)
	## Racine, Hart and Li (2006)
	hrl.region <- hrl.test(y,x,w=x[,3],data.type,bw=bw.lcls.lscv,nb=B.se)
	hrl.year <- hrl.test(y,x,w=x[,4],data.type,bw=bw.lcls.lscv,nb=B.se)

	## Table 8.4 test stats
	print.default(c(hlr.gq.lscv$p.value.norm,lv.discrete.lscv.k$p.value.norm,lv.discrete.lscv.h$p.value.norm,hrl.region$p.value,hrl.year$p.value))




