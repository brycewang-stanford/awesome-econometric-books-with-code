## Code to replicate the examples in Chapter 6 - Regression Testing
## See the relevant source code in the file "chapter6.code.R"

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

	## Calling the source code for Chapters 4, 5 & 6
	source("sourcecode/chapter4.code.R")
	source("sourcecode/chapter5.code.R")
	source("sourcecode/chapter6.code.R")

	## Data
	dat <- read.csv("data/hp.data.csv", header=TRUE)
   	dat <- subset(dat, complete.cases(dat))
  	attach(dat)

	y <- y/mean(y)
  	k <- k/mean(k)
  	h <- h/mean(h)

	x <- cbind(k,h)
	x.name <- dimnames(x)[[2]]

	n <- nrow(x)
	q <- ncol(x)
	q1 <- q+1
	ones <- rep(1,n)

	## Dimensions of the data and other useful values
	n <- nrow(x)
	q <- ncol(x)

	B.se <- 399

	## Rule of thumb bandwidths
	bw.rot <- numeric(q)

	for (j in 1:q){

		bw.rot[j] <- 1.06*sd(x[,j])*n^(-1/(4+q))

	}

	## Bandwidths (from Chapter 5 replication code)
	bw.lcls.lscv <- c(1.1254698,0.9537931)
	bw.llls.lscv <- c(2.631145,1.853628)
	bw.lqls.lscv <- c(4.698083,8.120611)

	bw.lcls.aicc <- c(0.197575,0.824810)
	bw.llls.aicc <- c(0.7112662,0.2651623)
	bw.lqls.aicc <- c(0.6928440,0.3027284)

	## Creating the parametric production functions
	cd.pf <-  as.formula(y~a1*x[,1]^a2*x[,2]^a3)

	## Starting values
	## Only necessary when using the NLS test
	cd.sv.alt<-list(a1=1.0,a2=0.9,a3=0.1)
	cd.sv.alt1<-list(a1=2.0,a2=0.9,a3=0.1)
	cd.sv<-list(a1=0.1,a2=0.9,a3=0.1)

	## Creating the x matricies for the least-squares estimates
	## Only necessary when including higher-order terms
	x.gq <- cbind(x[,1],x[,2],(x[,1]^2),(x[,2]^2),(x[,1]*x[,2]))
	x.gl <- cbind(x[,1],x[,2],x[,1]^(1/2)*x[,2]^(1/2))

	## Ullah (1985) Test
	## If no bandwidth is given, the default is LSCV
	## If no nonparametric estimator is given, default is LCLS
	ullah.cd.lcls.rot <- ullah.nls(y=y,x=x,pf=cd.pf,sv=cd.sv,np.est="lcls",bw=bw.rot,nb=B.se)
	ullah.ces.lcls.rot <- ullah.ces(y=y,x=x,np.est="lcls",bw=bw.rot,nb=B.se)
	ullah.gq.lcls.rot <- ullah.ls(y=y,x=x,x.p=x.gq,np.est="lcls",bw=bw.rot,nb=B.se)
	ullah.gl.lcls.rot <- ullah.ls(y=y,x=x,x.p=x.gl,np.est="lcls",bw=bw.rot,nb=B.se)

	ullah.cd.llls.rot <- ullah.nls(y=y,x=x,pf=cd.pf,sv=cd.sv,np.est="llls",bw=bw.rot,nb=B.se)
	ullah.ces.llls.rot <- ullah.ces(y=y,x=x,np.est="llls",bw=bw.rot,nb=B.se)
	ullah.gq.llls.rot <- ullah.ls(y=y,x=x,x.p=x.gq,np.est="llls",bw=bw.rot,nb=B.se)
	ullah.gl.llls.rot <- ullah.ls(y=y,x=x,x.p=x.gl,np.est="llls",bw=bw.rot,nb=B.se)

	ullah.cd.lqls.rot <- ullah.nls(y=y,x=x,pf=cd.pf,sv=cd.sv.alt,np.est="lqls",bw=bw.rot,nb=B.se)
	ullah.ces.lqls.rot <- ullah.ces(y=y,x=x,np.est="lqls",bw=bw.rot,nb=B.se)
	ullah.gq.lqls.rot <- ullah.ls(y=y,x=x,x.p=x.gq,np.est="lqls",bw=bw.rot,nb=B.se)
	ullah.gl.lqls.rot <- ullah.ls(y=y,x=x,x.p=x.gl,np.est="lqls",bw=bw.rot,nb=B.se)

	ullah.cd.lcls.lscv <- ullah.nls(y=y,x=x,pf=cd.pf,sv=cd.sv,np.est="lcls",bw=bw.lcls.lscv,nb=B.se)
	ullah.ces.lcls.lscv <- ullah.ces(y=y,x=x,np.est="lcls",bw=bw.lcls.lscv,nb=B.se)
	ullah.gq.lcls.lscv <- ullah.ls(y=y,x=x,x.p=x.gq,np.est="lcls",bw=bw.lcls.lscv,nb=B.se)
	ullah.gl.lcls.lscv <- ullah.ls(y=y,x=x,x.p=x.gl,np.est="lcls",bw=bw.lcls.lscv,nb=B.se)

	ullah.cd.llls.lscv <- ullah.nls(y=y,x=x,pf=cd.pf,sv=cd.sv.alt1,np.est="llls",bw=bw.llls.lscv,nb=B.se)
	ullah.ces.llls.lscv <- ullah.ces(y=y,x=x,np.est="llls",bw=bw.llls.lscv,nb=B.se)
	ullah.gq.llls.lscv <- ullah.ls(y=y,x=x,x.p=x.gq,np.est="llls",bw=bw.llls.lscv,nb=B.se)
	ullah.gl.llls.lscv <- ullah.ls(y=y,x=x,x.p=x.gl,np.est="llls",bw=bw.llls.lscv,nb=B.se)

	ullah.cd.lqls.lscv <- ullah.nls(y=y,x=x,pf=cd.pf,sv=cd.sv.alt,np.est="lqls",bw=bw.lqls.lscv,nb=B.se)
	ullah.ces.lqls.lscv <- ullah.ces(y=y,x=x,np.est="lqls",bw=bw.lqls.lscv,nb=B.se)
	ullah.gq.lqls.lscv <- ullah.ls(y=y,x=x,x.p=x.gq,np.est="lqls",bw=bw.lqls.lscv,nb=B.se)
	ullah.gl.lqls.lscv <- ullah.ls(y=y,x=x,x.p=x.gl,np.est="lqls",bw=bw.lqls.lscv,nb=B.se)

	ullah.cd.lcls.aicc <- ullah.nls(y=y,x=x,pf=cd.pf,sv=cd.sv,np.est="lcls",bw=bw.lcls.aicc,nb=B.se)
	ullah.ces.lcls.aicc <- ullah.ces(y=y,x=x,np.est="lcls",bw=bw.lcls.aicc,nb=B.se)
	ullah.gq.lcls.aicc <- ullah.ls(y=y,x=x,x.p=x.gq,np.est="lcls",bw=bw.lcls.aicc,nb=B.se)
	ullah.gl.lcls.aicc <- ullah.ls(y=y,x=x,x.p=x.gl,np.est="lcls",bw=bw.lcls.aicc,nb=B.se)

	ullah.cd.llls.aicc <- ullah.nls(y=y,x=x,pf=cd.pf,sv=cd.sv,np.est="llls",bw=bw.llls.aicc,nb=B.se)
	ullah.ces.llls.aicc <- ullah.ces(y=y,x=x,np.est="llls",bw=bw.llls.aicc,nb=B.se)
	ullah.gq.llls.aicc <- ullah.ls(y=y,x=x,x.p=x.gq,np.est="llls",bw=bw.llls.aicc,nb=B.se)
	ullah.gl.llls.aicc <- ullah.ls(y=y,x=x,x.p=x.gl,np.est="llls",bw=bw.llls.aicc,nb=B.se)

	ullah.cd.lqls.aicc <- ullah.nls(y=y,x=x,pf=cd.pf,sv=cd.sv.alt,np.est="lqls",bw=bw.lqls.aicc,nb=B.se)
	ullah.ces.lqls.aicc <- ullah.ces(y=y,x=x,np.est="lqls",bw=bw.lqls.aicc,nb=B.se)
	ullah.gq.lqls.aicc <- ullah.ls(y=y,x=x,x.p=x.gq,np.est="lqls",bw=bw.lqls.aicc,nb=B.se)
	ullah.gl.lqls.aicc <- ullah.ls(y=y,x=x,x.p=x.gl,np.est="lqls",bw=bw.lqls.aicc,nb=B.se)

	## Table 6.1
	m <- matrix(ncol=4, nrow=13)
	colnames(m) <- c("CD", "CES", "GQ", "GL")
	rownames(m) <- c("", "ROT", "  LCLS", "  LLLS", "  LQLS", "LSCV", "  LCLS", "  LLLS", "  LQLS", "AICc", "  LCLS", "  LLLS", "  LQLS")

	m[3,] <- c(ullah.cd.lcls.rot$p.value,ullah.ces.lcls.rot$p.value,ullah.gq.lcls.rot$p.value,ullah.gl.lcls.rot$p.value)
	m[4,] <- c(ullah.cd.llls.rot$p.value,ullah.ces.llls.rot$p.value,ullah.gq.llls.rot$p.value,ullah.gl.llls.rot$p.value)
	m[5,] <- c(ullah.cd.lqls.rot$p.value,ullah.ces.lqls.rot$p.value,ullah.gq.lqls.rot$p.value,ullah.gl.lqls.rot$p.value)

	m[7,] <- c(ullah.cd.lcls.lscv$p.value,ullah.ces.lcls.lscv$p.value,ullah.gq.lcls.lscv$p.value,ullah.gl.lcls.lscv$p.value)
	m[8,] <- c(ullah.cd.llls.lscv$p.value,ullah.ces.llls.lscv$p.value,ullah.gq.llls.lscv$p.value,ullah.gl.llls.lscv$p.value)
	m[9,] <- c(ullah.cd.lqls.lscv$p.value,ullah.ces.lqls.lscv$p.value,ullah.gq.lqls.lscv$p.value,ullah.gl.lqls.lscv$p.value)

	m[11,] <- c(ullah.cd.lcls.aicc$p.value,ullah.ces.lcls.aicc$p.value,ullah.gq.lcls.aicc$p.value,ullah.gl.lcls.aicc$p.value)
	m[12,] <- c(ullah.cd.llls.aicc$p.value,ullah.ces.llls.aicc$p.value,ullah.gq.llls.aicc$p.value,ullah.gl.llls.aicc$p.value)
	m[13,] <- c(ullah.cd.lqls.aicc$p.value,ullah.ces.lqls.aicc$p.value,ullah.gq.lqls.aicc$p.value,ullah.gl.lqls.aicc$p.value)

	toLatex(m, digits=4)

	## Li and Wang (1998) Test
	## Testing, if no bandwidth is given, the default is LCLS with LSCV
	## Notice the slight difference in the functions depending upon your parametric model
	## Calls for Li and Wang (1998) test for various bandwidths and parametric forms
	lw.cd.lcls.rot <- lw.nls(y=y,x=x,pf=cd.pf,sv=cd.sv,bw=bw.rot,nb=B.se)
	lw.ces.lcls.rot <- lw.ces(y=y,x=x,bw=bw.rot,nb=B.se)
	lw.gq.lcls.rot <- lw.ls(y=y,x=x,x.p=x.gq,bw=bw.rot,nb=B.se)
	lw.gl.lcls.rot <- lw.ls(y=y,x=x,x.p=x.gl,bw=bw.rot,nb=B.se)

	lw.cd.lcls.lscv <- lw.nls(y=y,x=x,pf=cd.pf,sv=cd.sv.alt1,bw=bw.lcls.lscv,nb=B.se)
	lw.ces.lcls.lscv <- lw.ces(y=y,x=x,bw=bw.lcls.lscv,nb=B.se)
	lw.gq.lcls.lscv <- lw.ls(y=y,x=x,x.p=x.gq,bw=bw.lcls.lscv,nb=B.se)
	lw.gl.lcls.lscv <- lw.ls(y=y,x=x,x.p=x.gl,bw=bw.lcls.lscv,nb=B.se)

	lw.cd.lcls.aicc <- lw.nls(y=y,x=x,pf=cd.pf,sv=cd.sv,bw=bw.lcls.aicc,nb=B.se)
	lw.ces.lcls.aicc <- lw.ces(y=y,x=x,bw=bw.lcls.aicc,nb=B.se)
	lw.gq.lcls.aicc <- lw.ls(y=y,x=x,x.p=x.gq,bw=bw.lcls.aicc,nb=B.se)
	lw.gl.lcls.aicc <- lw.ls(y=y,x=x,x.p=x.gl,bw=bw.lcls.aicc,nb=B.se)

	## Table 6.2
	m <- matrix(ncol=4, nrow=3)
	colnames(m) <- c("CD", "CES", "GQ", "GL")
	rownames(m) <- c("", "I_n","T_n")

	m[2,] <- c(lw.cd.lcls.lscv$p.value.un,lw.ces.lcls.lscv$p.value.un,lw.gq.lcls.lscv$p.value.un,lw.gl.lcls.lscv$p.value.un)
	m[3,] <- c(lw.cd.lcls.lscv$p.value.norm,lw.ces.lcls.lscv$p.value.norm,lw.gq.lcls.lscv$p.value.norm,lw.gl.lcls.lscv$p.value.norm)

	toLatex(m, digits=4)

	## Omitted variables testing (Lavergne and Vuong, 2000)
	## Bandwidths for w
	bw.lcls.lscv.k <- 0.6971227
	bw.lcls.lscv.h <- 1.821857
	bw.lcls.aicc.k <- 0.1890336 
	bw.lcls.aicc.h <- 0.1983433

	## Calls for Lavergne and Vuong (2000) test irrelevance of h and k, respectively
	## Note that when testing for irrelevance of variables the remaining must be in w
	lv.lcls.lscv.h <- lv.test(y=y,x=x,w=x[,1],np.est="lcls",np.bw="lscv",bw.x=bw.lcls.lscv,bw.w=bw.lcls.lscv.k,nb=B.se)
	lv.lcls.lscv.k <- lv.test(y=y,x=x,w=x[,2],np.est="lcls",np.bw="lscv",bw.x=bw.lcls.lscv,bw.w=bw.lcls.lscv.h,nb=B.se)
	lv.lcls.aicc.h <- lv.test(y=y,x=x,w=x[,1],np.est="lcls",np.bw="aicc",bw.x=bw.lcls.aicc,bw.w=bw.lcls.aicc.k,nb=B.se)
	lv.lcls.aicc.k <- lv.test(y=y,x=x,w=x[,2],np.est="lcls",np.bw="aicc",bw.x=bw.lcls.aicc,bw.w=bw.lcls.aicc.h,nb=B.se)

	## Zheng (2009) Test for heteroskedasticity
	zheng.lcls.rot <- zheng.test(y=y,x=x,np.est="lcls",np.bw="rot",bw=bw.rot,nb=B.se)
	zheng.lcls.lscv <- zheng.test(y=y,x=x,np.est="lcls",np.bw="lscv",bw=bw.lcls.lscv,nb=B.se)
	zheng.lcls.aicc <- zheng.test(y=y,x=x,np.est="lcls",np.bw="aicc",bw=bw.lcls.aicc,nb=B.se)

	## Table 6.3
	m <- matrix(ncol=3, nrow=4)
	colnames(m) <- c("T_n", "T_{n,crit}", "p-value")
	rownames(m) <- c("", "ROT","LSCV","AICc")

	m[2,] <- c(zheng.lcls.rot$tstat.norm,quantile(zheng.lcls.rot$boot.tstat.norm,0.95),zheng.lcls.rot$p.value.norm)
	m[3,] <- c(zheng.lcls.lscv$tstat.norm,quantile(zheng.lcls.lscv$boot.tstat.norm,0.95),zheng.lcls.lscv$p.value.norm)
	m[4,] <- c(zheng.lcls.aicc$tstat.norm,quantile(zheng.lcls.aicc$boot.tstat.norm,0.95),zheng.lcls.aicc$p.value.norm)

	toLatex(m, digits=4)

	## pdf tests on regression output
	## Estimation
	thetahat <- llls(y=y,x=x,h=bw.llls.lscv)
	mhat <- thetahat[,1]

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

		thetahat.star <- llls(y.new,x,bw.llls.lscv)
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

	x.share.1 <- subset(x.share,region==1)
	x.share.2 <- subset(x.share,region==2)
	x.share.3 <- subset(x.share,region==3)
	x.share.4 <- subset(x.share,region==4)
	x.share.5 <- subset(x.share,region==5)
	x.share.6 <- subset(x.share,region==6)
	x.share.7 <- subset(x.share,region==7)

	rts.1 <- subset(rts,region==1)
	rts.2 <- subset(rts,region==2)
	rts.3 <- subset(rts,region==3)
	rts.4 <- subset(rts,region==4)
	rts.5 <- subset(rts,region==5)
	rts.6 <- subset(rts,region==6)
	rts.7 <- subset(rts,region==7)

	## Putting standard errors with the median shares and rts
	## Note that I took the 51st percentile for two of them 
	##	because the medians had way too large se's
	x.share.k.1 <- quantile(x.share.1[,1], 0.51)
	x.share.k.2 <- quantile(x.share.2[,1], 0.50)
	x.share.k.3 <- quantile(x.share.3[,1], 0.50)
	x.share.k.4 <- quantile(x.share.4[,1], 0.50)
	x.share.k.5 <- quantile(x.share.5[,1], 0.51)
	x.share.k.6 <- quantile(x.share.6[,1], 0.50)
	x.share.k.7 <- quantile(x.share.7[,1], 0.50)

	x.share.h.1 <- quantile(x.share.1[,2], 0.50)
	x.share.h.2 <- quantile(x.share.2[,2], 0.50)
	x.share.h.3 <- quantile(x.share.3[,2], 0.50)
	x.share.h.4 <- quantile(x.share.4[,2], 0.50)
	x.share.h.5 <- quantile(x.share.5[,2], 0.50)
	x.share.h.6 <- quantile(x.share.6[,2], 0.50)
	x.share.h.7 <- quantile(x.share.7[,2], 0.50)

	x.rts.1 <- quantile(rts.1, 0.50)
	x.rts.2 <- quantile(rts.2, 0.50)
	x.rts.3 <- quantile(rts.3, 0.50)
	x.rts.4 <- quantile(rts.4, 0.50)
	x.rts.5 <- quantile(rts.5, 0.50)
	x.rts.6 <- quantile(rts.6, 0.50)
	x.rts.7 <- quantile(rts.7, 0.50)

	x.share.k.e.1 <- share.se[which.min(abs(quantile(x.share.1[,1], 0.51)-x.share.1[,1]))]
	x.share.k.e.2 <- share.se[which.min(abs(quantile(x.share.2[,1], 0.50)-x.share.2[,1]))]
	x.share.k.e.3 <- share.se[which.min(abs(quantile(x.share.3[,1], 0.50)-x.share.3[,1]))]
	x.share.k.e.4 <- share.se[which.min(abs(quantile(x.share.4[,1], 0.50)-x.share.4[,1]))]
	x.share.k.e.5 <- share.se[which.min(abs(quantile(x.share.5[,1], 0.51)-x.share.5[,1]))]
	x.share.k.e.6 <- share.se[which.min(abs(quantile(x.share.6[,1], 0.50)-x.share.6[,1]))]
	x.share.k.e.7 <- share.se[which.min(abs(quantile(x.share.7[,1], 0.50)-x.share.7[,1]))]

	x.share.h.e.1 <- share.se[which.min(abs(quantile(x.share.1[,2], 0.50)-x.share.1[,2]))]
	x.share.h.e.2 <- share.se[which.min(abs(quantile(x.share.2[,2], 0.50)-x.share.2[,2]))]
	x.share.h.e.3 <- share.se[which.min(abs(quantile(x.share.3[,2], 0.50)-x.share.3[,2]))]
	x.share.h.e.4 <- share.se[which.min(abs(quantile(x.share.4[,2], 0.50)-x.share.4[,2]))]
	x.share.h.e.5 <- share.se[which.min(abs(quantile(x.share.5[,2], 0.50)-x.share.5[,2]))]
	x.share.h.e.6 <- share.se[which.min(abs(quantile(x.share.6[,2], 0.50)-x.share.6[,2]))]
	x.share.h.e.7 <- share.se[which.min(abs(quantile(x.share.7[,2], 0.50)-x.share.7[,2]))]

	x.rts.e.1 <- share.se[which.min(abs(quantile(rts.1, 0.50)-rts.1))]
	x.rts.e.2 <- share.se[which.min(abs(quantile(rts.2, 0.50)-rts.2))]
	x.rts.e.3 <- share.se[which.min(abs(quantile(rts.3, 0.50)-rts.3))]
	x.rts.e.4 <- share.se[which.min(abs(quantile(rts.4, 0.50)-rts.4))]
	x.rts.e.5 <- share.se[which.min(abs(quantile(rts.5, 0.50)-rts.5))]
	x.rts.e.6 <- share.se[which.min(abs(quantile(rts.6, 0.50)-rts.6))]
	x.rts.e.7 <- share.se[which.min(abs(quantile(rts.7, 0.50)-rts.7))]

	## Table 6.5
	m <- matrix(ncol=3, nrow=15)
	colnames(m) <- c("elasticity(K)", "elasticity(HL)", "RTS")
	rownames(m) <- c("", "OECD","","SSA","","LA","","MENA","","EA","","CE","","SA","")

	m[2,] <- c(x.share.k.1,x.share.h.1,x.rts.1)
	m[3,] <- c(x.share.k.e.1,x.share.h.e.1,x.rts.e.1)
	m[4,] <- c(x.share.k.2,x.share.h.2,x.rts.2)
	m[5,] <- c(x.share.k.e.2,x.share.h.e.2,x.rts.e.2)
	m[6,] <- c(x.share.k.3,x.share.h.3,x.rts.3)
	m[7,] <- c(x.share.k.e.3,x.share.h.e.3,x.rts.e.3)
	m[8,] <- c(x.share.k.4,x.share.h.4,x.rts.4)
	m[9,] <- c(x.share.k.e.4,x.share.h.e.4,x.rts.e.4)
	m[10,] <- c(x.share.k.5,x.share.h.5,x.rts.5)
	m[11,] <- c(x.share.k.e.5,x.share.h.e.5,x.rts.e.5)
	m[12,] <- c(x.share.k.6,x.share.h.6,x.rts.6)
	m[13,] <- c(x.share.k.e.6,x.share.h.e.6,x.rts.e.6)
	m[14,] <- c(x.share.k.7,x.share.h.7,x.rts.7)
	m[15,] <- c(x.share.k.e.7,x.share.h.e.7,x.rts.e.7)

	toLatex(m, digits=4)
			
	## Li (1996) tests -- for equality
	li.share.k.12 <- li.test(x.share.1[,1],x.share.2[,1],bw.x=NULL,bw.y=NULL,nb=B.se)
	li.share.k.13 <- li.test(x.share.1[,1],x.share.3[,1],bw.x=NULL,bw.y=NULL,nb=B.se)
	li.share.k.14 <- li.test(x.share.1[,1],x.share.4[,1],bw.x=NULL,bw.y=NULL,nb=B.se)
	li.share.k.15 <- li.test(x.share.1[,1],x.share.5[,1],bw.x=NULL,bw.y=NULL,nb=B.se)
	li.share.k.16 <- li.test(x.share.1[,1],x.share.6[,1],bw.x=NULL,bw.y=NULL,nb=B.se)
	li.share.k.17 <- li.test(x.share.1[,1],x.share.7[,1],bw.x=NULL,bw.y=NULL,nb=B.se)

	li.share.h.12 <- li.test(x.share.1[,2],x.share.2[,2],bw.x=NULL,bw.y=NULL,nb=B.se)
	li.share.h.13 <- li.test(x.share.1[,2],x.share.3[,2],bw.x=NULL,bw.y=NULL,nb=B.se)
	li.share.h.14 <- li.test(x.share.1[,2],x.share.4[,2],bw.x=NULL,bw.y=NULL,nb=B.se)
	li.share.h.15 <- li.test(x.share.1[,2],x.share.5[,2],bw.x=NULL,bw.y=NULL,nb=B.se)
	li.share.h.16 <- li.test(x.share.1[,2],x.share.6[,2],bw.x=NULL,bw.y=NULL,nb=B.se)
	li.share.h.17 <- li.test(x.share.1[,2],x.share.7[,2],bw.x=NULL,bw.y=NULL,nb=B.se)

	li.rts.12 <- li.test(rts.1,rts.2,bw.x=NULL,bw.y=NULL,nb=B.se)
	li.rts.13 <- li.test(rts.1,rts.3,bw.x=NULL,bw.y=NULL,nb=B.se)
	li.rts.14 <- li.test(rts.1,rts.4,bw.x=NULL,bw.y=NULL,nb=B.se)
	li.rts.15 <- li.test(rts.1,rts.5,bw.x=NULL,bw.y=NULL,nb=B.se)
	li.rts.16 <- li.test(rts.1,rts.6,bw.x=NULL,bw.y=NULL,nb=B.se)
	li.rts.17 <- li.test(rts.1,rts.7,bw.x=NULL,bw.y=NULL,nb=B.se)

	## Table 6.6
	m <- matrix(ncol=3, nrow=8)
	colnames(m) <- c("elasticity(K)", "elasticity(HL)", "RTS")
	rownames(m) <- c("","OECD","SSA","LA","MENA","EA","CE","SA")

	m[2,] <- c(1,1,1)
	m[3,] <- c(li.share.k.12$p.value.norm,li.share.h.12$p.value.norm,li.rts.12$p.value.norm)
	m[4,] <- c(li.share.k.13$p.value.norm,li.share.h.13$p.value.norm,li.rts.13$p.value.norm)
	m[5,] <- c(li.share.k.14$p.value.norm,li.share.h.14$p.value.norm,li.rts.14$p.value.norm)
	m[6,] <- c(li.share.k.15$p.value.norm,li.share.h.15$p.value.norm,li.rts.15$p.value.norm)
	m[7,] <- c(li.share.k.16$p.value.norm,li.share.h.16$p.value.norm,li.rts.16$p.value.norm)
	m[8,] <- c(li.share.k.17$p.value.norm,li.share.h.17$p.value.norm,li.rts.17$p.value.norm)

	toLatex(m, digits=4)

	## Figures
	## Figure 6.1
	x.plot <- as.matrix(ullah.cd.lcls.lscv$boot.tstat)[order(ullah.cd.lcls.lscv$boot.tstat),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	plot(x.plot,y.plot,type='l',lwd=2,col="blue",ylim=c(0,1.2),xlim=c(0,2.5),lty=1,xlab="Bootstrap test statistics",ylab="Density")

	x.plot <- as.matrix(ullah.cd.llls.lscv$boot.tstat)[order(ullah.cd.llls.lscv$boot.tstat),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	lines(x.plot,y.plot,lwd=2,col="red",lty=2)

	x.plot <- as.matrix(ullah.cd.lqls.lscv$boot.tstat)[order(ullah.cd.lqls.lscv$boot.tstat),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	lines(x.plot,y.plot,lwd=2,col="black",lty=3)

	legend(2.0,1.0,legend=c("LCLS","LLLS","LQLS"),
		lty=c(1,2,3),
		lwd=rep(2,5),
		col=c("blue","red","black"))

	dev.new()

	## Figure 6.2
	x.plot <- as.matrix(lw.ces.lcls.rot$boot.tstat.norm)[order(lw.ces.lcls.rot$boot.tstat.norm),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	plot(x.plot,y.plot,type='l',lwd=2,col="blue",ylim=c(0,0.14),xlim=c(-2,20),lty=1,
		xlab="Bootstrap normalized test statistics",ylab="Density")

	x.plot <- as.matrix(lw.ces.lcls.lscv$boot.tstat.norm)[order(lw.ces.lcls.lscv$boot.tstat.norm),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	lines(x.plot,y.plot,lwd=2,col="red",lty=2)

	x.plot <- as.matrix(lw.ces.lcls.aicc$boot.tstat.norm)[order(lw.ces.lcls.aicc$boot.tstat.norm),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	lines(x.plot,y.plot,lwd=2,col="black",lty=3)

	legend(12.5,0.12,legend=c("ROT","LSCV","AICc"),
		lty=c(1,2,3),
		lwd=rep(2,5),
		col=c("blue","red","black"))

	dev.new()

	## Figure 6.3
	x.plot <- as.matrix(lv.lcls.lscv.k$boot.tstat.norm)[order(lv.lcls.lscv.k$boot.tstat.norm),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	plot(x.plot,y.plot,type='l',lwd=2,col="blue",ylim=c(0,0.5),lty=1,xlim=c(0,8),
		xlab="Null distribution for test of irrelevance of physical capital",ylab="Density")

	abline(v=quantile(x.plot,0.95),col="grey",lty=1)

	x.plot <- seq(-4,4,length=500)
	y.plot <- 1/sqrt(2*pi)*exp(-x.plot^2/2)

	lines(x.plot,y.plot,lwd=2,col="red",lty=2)

	abline(v=1.65,col="grey",lty=2)

	legend(3.5,0.45,legend=c("Bootstrap","N(0,1)"),
		lty=c(1,2),
		lwd=rep(2,5),
		col=c("blue","red"))

	dev.new()

	## Figure 6.4
	x.plot <- as.matrix(x.share.1[,2])[order(x.share.1[,2]),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	plot(x.plot,y.plot,type='l',xlim=c(0.05,1.25),lwd=2,col="blue",lty=1,xlab="Elasticity of human capital augmented labor",ylab="Density")

	x.plot <- as.matrix(x.share.4[,2])[order(x.share.4[,2]),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	lines(x.plot,y.plot,lwd=2,col="red",lty=2)

	x.plot <- as.matrix(x.share.5[,2])[order(x.share.5[,2]),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	lines(x.plot,y.plot,lwd=2,col="black",lty=3)

	legend(0.7,2.5,legend=c("OECD","Middle East", "East Asia"),
		lty=c(1,2,3),
		lwd=rep(2,5),
		col=c("blue","red","black"))





