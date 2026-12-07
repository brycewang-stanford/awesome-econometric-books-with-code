## Code to replicate the examples in Chapter 12 - Constrained Regression
## See the relevant source code in the file "chapter12.code.R"

	rm(list=ls())
	set.seed(123456)

	dat <- read.csv("data/hp.data.csv", header=TRUE)
	dat <- subset(dat, complete.cases(dat))
	attach(dat)

	## Scaling the data because in levels it often has problems in LSCV

	lypc <- log(y/POP)
	lkpc <- log(k/POP)
	lhpc <- log(h/POP)

	detach(dat)

	data.use <- data.frame(ly=lypc,lk=lkpc,lh=lhpc)

	## Load in necessary libraries, np and quadprog packages
	## at the moment
	library(np)
	library(quadprog)
	library(minqa)

	## Load in lib_lp.R source file for constrained estimation
	source("sourcecode/cons_lib.R")

	kernel <- "gaussian"
	source("sourcecode/chapter5.code.R")

	## Generate the local linear bandwidth object
	bw <- npregbw(ly~lk+lh,regtype="ll",
					   data=data.use,
					   bwmethod="cv.aic",
					   nmulti=10)


	## Compute the unrestricted model and gradients
	model.unres <- npreg(bws=bw,data=data.use,gradients=TRUE)
	model.gradient.unres <- gradients(model.unres)

	## Start from uniform weights equal to 1/n. If constraints are
	## non-binding these are optimal.
	n <- length(data.use$ly)
	p <- rep(1/n,n)
	Dmat <- diag(1,n,n)
	dvec <- as.vector(p)

	Aymat.unres.mean <- Aymat.lp(j.reg=0,mydata.train=data.use,
							mydata.eval=data.use,
							bws=bw,p=1,warning.immediate=TRUE)

	Aymat.unres.fp1 <- Aymat.lp(j.reg=1,mydata.train=data.use,
							mydata.eval=data.use,
							bws=bw,p=1,warning.immediate=FALSE)

	Aymat.unres.fp2 <- Aymat.lp(j.reg=2,mydata.train=data.use,
  							mydata.eval=data.use,
							bws=bw,p=1,warning.immediate=FALSE)

	## Don't forget to divide by n as Aymat is scaled
	## Conditional mean  
	model.fit.unres <- rowSums(Aymat.unres.mean)/n
	# First partials
	model.fp.unres <- cbind(rowSums(Aymat.unres.fp1)/n,
						rowSums(Aymat.unres.fp2)/n)

	## As a check model.fp.unres should be identical
	## to model.gradient.unres
	all.equal(model.fp.unres,model.gradient.unres)

	## Now setup constraint matrix and vector
	## Here is Amat for 
	## First Derivative Restrictions  
	Amat <- t(rbind(rep(1,n),
                 Aymat.unres.fp1,
                 Aymat.unres.fp2))

	## Determine how many constraints are violated initially
	length(which(t(Amat)%*%p<0))

	## Here is bvec
	## For first derivatives
	lower=-0.0005
	bvec <- c(1,rep(lower,n),rep(lower,n))

	## Solve the quadratic programming problem
  
	QP.output <- solve.QP(Dmat=Dmat,dvec=dvec,
                      Amat=Amat,bvec=bvec,meq=1)

	## Get the solution and update the uniform weights
  
	w.hat <- QP.output$solution

	## Check to make sure all constraints are satisfied
	check <- t(Amat)%*%w.hat-bvec
	all(check>=-0.0000000001)

	model.fp.res <- t(Amat)%*%w.hat

	## Note first restriction is sum to one so we can 
	## drop that
	model.fp.res <- model.fp.res[-1]
	model.fp.res1 <- matrix(model.fp.res,n,2)

	## Table 12.1 
	model.gradient.unres1 <- model.gradient.unres[,1]
	model.gradient.unres2 <- model.gradient.unres[,2]
	model.fp.res11 <- model.fp.res1[,1]
	model.fp.res12 <- model.fp.res1[,2]

	m <- matrix(ncol=4, nrow=5)
	colnames(m) <- c("UN(K)","RES(K)","UN(HL)","RES(HL)")
	rownames(m) <- c("D_10","Q_25","Q_50","Q_75","D_90")

	m[1,] <- c(quantile(model.gradient.unres1,0.10),quantile(model.fp.res11,0.10),
			quantile(model.gradient.unres2,0.10),quantile(model.fp.res12,0.10))
	m[2,] <- c(quantile(model.gradient.unres1,0.25),quantile(model.fp.res11,0.25),
			quantile(model.gradient.unres2,0.25),quantile(model.fp.res12,0.25))
	m[3,] <- c(quantile(model.gradient.unres1,0.5),quantile(model.fp.res11,0.5),
			quantile(model.gradient.unres2,0.5),quantile(model.fp.res12,0.5))
	m[4,] <- c(quantile(model.gradient.unres1,0.75),quantile(model.fp.res11,0.75),
			quantile(model.gradient.unres2,0.75),quantile(model.fp.res12,0.75))
	m[5,] <- c(quantile(model.gradient.unres1,0.90),quantile(model.fp.res11,0.90),
			quantile(model.gradient.unres2,0.90),quantile(model.fp.res12,0.90))

	print.default(m)

	## Figure 12.4
	plot(model.fp.unres[,1],model.fp.unres[,1],cex=0.9,pch=1,
		 xlab="Unconstrained Gradient Estimate",
		 ylab="Gradient Estimate")
	points(model.fp.unres[,1],model.fp.res1[,1],cex=0.9,pch=2)
	abline(h=0,v=0,lwd=1.5)
	legend(0.05,0.94,legend=c("Unconstrained","Constrained"),pch=c(1,2))
	dev.off()

	# ## Now for lh
	plot(model.fp.unres[,2],model.fp.unres[,2],cex=0.9,pch=1,
		 xlab="Unconstrained Gradient Estimate",
		 ylab="Gradient Estimate")
	points(model.fp.unres[,2],model.fp.res1[,2],cex=0.9,pch=2)
	abline(h=0,v=0,lwd=1.5)
	legend(0.05,3.7,legend=c("Unconstrained","Constrained"),pch=c(1,2))
	dev.off()

	par(mfrow=c(1,2))

	plot(model.fp.unres[,1],model.fp.unres[,1],cex=0.9,pch=1,
		xlab="Gradient Estimate",
		ylab="Gradient Estimate",
		sub="Physical Capital")
	points(model.fp.unres[,1],model.fp.res1[,1],cex=0.9,pch=2)
	abline(h=0,v=0,lwd=1.5)
	legend(0.05,-0.1,legend=c("Unconstrained","Constrained"),pch=c(1,2))

	plot(model.fp.unres[,2],model.fp.unres[,2],cex=0.9,pch=1,
		xlab="Gradient Estimate",
		ylab="Gradient Estimate",
		sub="Human Capital Augmented Labor")
	points(model.fp.unres[,2],model.fp.res1[,2],cex=0.9,pch=2)
	abline(h=0,v=0,lwd=1.5)
	legend(0.05,-0.8,legend=c("Unconstrained","Constrained"),pch=c(1,2))
	dev.new()

	## Here is Amat for 
	## Constant Returns to Scale Restriction 
	Aymat.unres.CRS <- Aymat.unres.fp1+Aymat.unres.fp2

	Amat <- t(rbind(rep(1,n),
                 Aymat.unres.CRS,
                 -Aymat.unres.CRS))

	## Determine how many constraints are violated initially
	length(which(t(Amat)%*%p!=1))

	## Here is bvec
	## For first derivatives
	lower <- 0.9995
	upper <- 1.0005
	bvec <- c(1,rep(lower,n),rep(-upper,n))

	## Solve the quadratic programming problem
  
	QP.output <- solve.QP(Dmat=Dmat,dvec=dvec,
                      Amat=Amat,bvec=bvec,meq=1)
  
	## Get the solution and update the uniform weights
  
	w.hat <- QP.output$solution

	## Check to make sure all constraints are satisfied
	check <- t(Amat)%*%w.hat-bvec
	all(check>=-0.0000000001)

	CRS.unres <- rowSums(Aymat.unres.CRS)/n
	CRS.res   <- t(Amat)%*%w.hat
	CRS.res   <- CRS.res[-1]
	CRS.res1 <- matrix(CRS.res,n,2)[,1]

	## Figure 12.5
	## Now plot out CRS
	plot(CRS.unres,cex=0.9,pch=1,
		xlab="Observation",
		ylab="RTS Estimate")
	abline(h=1,lwd=2,lty=2)
	dev.new()

	## Here is Amat for 
	## Decreasing Returns to Scale Restriction 
	Aymat.unres.RTS <- Aymat.unres.fp1+Aymat.unres.fp2

	Amat <- t(rbind(rep(1,n),
                 Aymat.unres.RTS,
                 -Aymat.unres.RTS))

	## Determine how many constraints are violated initially
	val <- -t(Amat)%*%p
	length(which(val>=1))

	## Here is bvec
	## For first derivatives
	upper <- 1
	lower <- 0
	bvec <- c(1,rep(lower,n),rep(-upper,n))

	## Solve the quadratic programming problem
  
	QP.output <- solve.QP(Dmat=Dmat,dvec=dvec,
                      Amat=Amat,bvec=bvec,meq=1)
  
	## Get the solution and update the uniform weights
  
	w.hat <- QP.output$solution

	## Check to make sure all constraints are satisfied
	check <- t(Amat)%*%w.hat-bvec
	all(check>=-0.0000000001)

	RTS.unres <- rowSums(Aymat.unres.CRS)/n
	RTS.res   <- t(Amat)%*%w.hat
	RTS.res   <- RTS.res[-1]
	RTS.res1 <- matrix(RTS.res,n,2)[,1]

	## Here is Amat for 
	## Constant Returns to Scale Restriction and Monotonicity
	Aymat.unres.RTS <- Aymat.unres.fp1+Aymat.unres.fp2

	Amat <- t(rbind(rep(1,n),
                 Aymat.unres.RTS,
                 -Aymat.unres.RTS,
                 Aymat.unres.fp1,
                 Aymat.unres.fp2))

	## Determine how many constraints are violated initially
	val <- -t(Amat)%*%p
	length(which(val>=1))

	## Here is bvec
	## For first derivatives
	upper <- 1.000005
	lower <- 0.999995
	lower1 <- -0.0005
	bvec <- c(1,rep(lower,n),rep(-upper,n),
			rep(lower1,n),rep(lower1,n))

	## Solve the quadratic programming problem 
	QP.output <- solve.QP(Dmat=Dmat,dvec=dvec,
                      Amat=Amat,bvec=bvec,meq=1)
  
	## Get the solution and update the uniform weights 
	w.hat <- QP.output$solution

	## Check to make sure all constraints are satisfied
	check <- t(Amat)%*%w.hat-bvec
	all(check>=-0.0000000001)

	## Plot CRS

	RTS.unres <- rowSums(Aymat.unres.RTS)/n
	RTS.res   <- t(Amat)%*%w.hat
	RTS.res   <- RTS.res[-1]
	RTS.res   <- matrix(RTS.res,n,4)
	RTS.res1  <- RTS.res[,1]

	## Figure 12.6
	par(mfrow=c(1,2))
	plot(model.fp.unres[,1],model.fp.unres[,1],cex=0.9,pch=1,
		xlab="Gradient Estimate",
		ylab="Gradient Estimate",
		sub="Phyical Capital")
	points(model.fp.unres[,1],RTS.res[,3],cex=0.9,pch=2)
	abline(h=0,v=0,lwd=1.5)
	legend(0.05,-0.05,legend=c("Unconstrained","Constrained"),pch=c(1,2))

	plot(model.fp.unres[,2],model.fp.unres[,2],cex=0.9,pch=1,
		xlab="Gradient Estimate",
		ylab="Gradient Estimate",
		sub="Human Capital Augmented Labor")
	points(model.fp.unres[,2],RTS.res[,4],cex=0.9,pch=2)
	abline(h=0,v=0,lwd=1.5)
	legend(0.15,-0.7,legend=c("Unconstrained","Constrained"),pch=c(1,2))