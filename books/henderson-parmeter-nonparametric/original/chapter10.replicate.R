## Code to replicate the examples in Chapter 10 - Instrumental Variable Regression
## See the relevant source code in the file "chapter10.code.R"

	rm(list=ls())
	set.seed(123456)

	## Libraries
	library(plm)
	library(minqa)
	library(AER)

	## Calling the source
  	source("sourcecode/chapter10.code.R")

	## Data
	data.use <- read.csv("data/hp.data.chapter10.csv",h=T)
	n <- length(data.use$y)

	p1 <- 3
	p2 <- 1
	kernel <- "gaussian"

	su2 <- SUh(p1=p1,p2=p2,d1=1,d2=1,dx=1)

	bw2 <- c(0.1497817, 0.1514044)
	bw1 <- bw2*n^(-(su2$upper-su2$lower)/(2*su2$gamma))

	data.use <- as.data.frame(data.use)

	## Estimate first stage, obtain residuals
	X  <- data.use$k
	Z1 <- data.use$h
	Z2 <- data.use$k1
	Z  <- data.frame(Z1,Z2)

	lpls.X <- lpls(y=X,x.train=Z,h=bw1,p=p1,kr=kernel)

	## Obtain Residuals
	Uhat <- X-lpls.X[,1]

	## Estimate second stage using X and Uhat
	Y   <- data.use$y
	XX  <- as.data.frame(X)
	ZZ1 <- as.data.frame(Z1)
	XX.train <- data.frame(X=XX,Z1,U=Uhat)
	ghat <- as.numeric()
	ghat.prime <- matrix(0,n,2)

	id <- sample(1:n)[1:ceiling(0.25*n)]

	for (j in 1:n){

		cat(paste("\rObservation", j, " of ",n))

		XX.eval <- expand.grid(X=XX[j,],Z1=ZZ1[j,],sort(Uhat)[id])
		XX.eval <- as.matrix(XX.eval)
		lpls.Y <- lpls(y=Y,x.train=XX.train,x.eval=XX.eval,
					h=c(bw2,bw2[1]),p=p2,kr=kernel)

		ghat[j] <- mean(lpls.Y[,1])
		ghat.prime[j,] <- colMeans(lpls.Y[,2:3])

	}

	XX.train <- data.frame(X=X,Z1=Z1)
	XX.train <- as.matrix(XX.train)

	lpls.Y <- lpls(y=Y,x.train=XX.train,
				h=bw2,p=p2,kr=kernel)

	ghat.noIV <- lpls.Y[,1]
	ghat.prime.noIV <- lpls.Y[,2:3]

	## Now bootstrap bandwidth selection
	## Pairs Bootstrap
	B <- 199

	ghat.IV.boot <- matrix(0,n,B)
	ghat.IV.prime.boot <- array(0,dim=c(n,2,B))

	ghat.noIV.boot <- matrix(0,n,B)
	ghat.noIV.prime.boot <- array(0,dim=c(n,2,B))

	for (b in 1:B){

		cat(paste("\rBootstrap", b, " of ",B))

		id.boot <- sample(1:n,replace=TRUE)

		data.star <- data.use[id.boot,]

		## Estimate first stage, obtain residuals
		X.star  <- data.star$k
		Z1.star <- data.star$h
		Z2.star <- data.star$k1
		Z.star  <- data.frame(Z1.star,Z2.star)

		lpls.X.star <- lpls(y=X.star,x.train=Z.star,h=bw1,p=p1,kr=kernel)

		## Obtain Residuals
		Uhat.star <- X.star-lpls.X.star[,1]

		## Estimate second stage using X and Uhat
		Y.star   <- data.star$y
		XX.star  <- as.data.frame(X.star)
		ZZ1.star <- as.data.frame(Z1.star)
		XX.train.star <- data.frame(X=XX.star,Z1.star,U=Uhat.star)

		for (j in 1:n){

			XX.eval <- expand.grid(X=XX[j,],Z1=ZZ1[j,],sort(Uhat)[id])
			XX.eval <- as.matrix(XX.eval)
			lpls.Y.star <- lpls(y=Y.star,x.train=XX.train.star,x.eval=XX.eval,
							h=c(bw2,bw2[1]),p=p2,kr=kernel)

			ghat.IV.boot[j,b]        <- mean(lpls.Y.star[,1])
			ghat.IV.prime.boot[j,,b] <- colMeans(lpls.Y.star[,2:3])

		}

		XX.train.star <- data.frame(X=X.star,Z1=Z1.star)
		XX.train.star <- as.matrix(XX.train.star)
		XX.eval  <- data.frame(X=X,Z1=Z1)
		XX.eval  <- as.matrix(XX.eval)

		lpls.Y <- lpls(y=Y.star,x.train=XX.train.star,x.eval=XX.eval,
					h=bw2,p=p2,kr=kernel)

		ghat.noIV.boot[,b] <- lpls.Y[,1]
		ghat.noIV.prime.boot[,,b] <- lpls.Y[,2:3]
	
	}

	## Now calculate standard errors
	ghat.prime.IV.se.boot   <- matrix(0,n,2)
	ghat.prime.noIV.se.boot <- matrix(0,n,2)

	ghat.IV.se.boot   <- sapply(1:n,function(i){sd(ghat.IV.boot[i,])})
	ghat.noIV.se.boot <- sapply(1:n,function(i){sd(ghat.noIV.boot[i,])})

	for (j in 1:2){ 

		ghat.prime.IV.se.boot[,j]   <- sapply(1:n,function(i){sd(ghat.IV.prime.boot[i,j,])})
    		ghat.prime.noIV.se.boot[,j] <- sapply(1:n,function(i){sd(ghat.noIV.prime.boot[i,j,])}) 

	} 

	## Table 10.3 estimates
	par.model <- ivreg(y~k+h|h+k1,data=data.use)
	iv.est <- coefficients(par.model)

	summary(ghat.prime)
	summary(ghat.prime.noIV)
	iv.est

	## Figures
	x.u.IV <- ghat.prime+2*ghat.prime.IV.se.boot
	x.l.IV <- ghat.prime-2*ghat.prime.IV.se.boot

	x.u.noIV <- ghat.prime.noIV+2*ghat.prime.noIV.se.boot
	x.l.noIV <- ghat.prime.noIV-2*ghat.prime.noIV.se.boot

	id.K.IV <- which(sign(x.u.IV[,1])==sign(x.l.IV[,1]))
	id.H.IV <- which(sign(x.u.IV[,2])==sign(x.l.IV[,2])) 

	id.K.noIV <- which(sign(x.u.noIV[,1])==sign(x.l.noIV[,1]))
	id.H.noIV <- which(sign(x.u.noIV[,2])==sign(x.l.noIV[,2]))

	## Figure 10.9
	par(mfrow=c(1,2))
	plot(ghat.prime.noIV[id.K.noIV,1],ghat.prime.noIV[id.K.noIV,1],pch=24,cex=0.7, 
		col=1, ylab="Physical Capital", xlab="Physical Capital", 
		bty="n",sub="a) Local Linear",
		xlim=c(-1,2),
		ylim=c(-1,2))
	points(ghat.prime.noIV[id.K.noIV,1],x.u.noIV[id.K.noIV,1],col=2, pch=24, cex=0.7)
	points(ghat.prime.noIV[id.K.noIV,1],x.l.noIV[id.K.noIV,1],col=3, pch=24, cex=0.7)
	abline(h=0)
	abline(v=0)
	abline(h=iv.est[2],lwd=2,lty=2)
	abline(v=iv.est[2],lwd=2,lty=2)

	plot(ghat.prime[id.K.IV,1],ghat.prime[id.K.IV,1],pch=24,cex=0.7, col=1, 
		ylab="Physical Capital", xlab="Physical Capital", 
		bty="n",sub="b) Su and Ullah Local Linear",
		xlim=c(-1,2),
		ylim=c(-1,2))
	points(ghat.prime[id.K.IV,1],x.u.IV[id.K.IV,1],col=2, pch=24, cex=0.7)
	points(ghat.prime[id.K.IV,1],x.l.IV[id.K.IV,1],col=3, pch=24, cex=0.7)
	abline(h=0)
	abline(v=0)
	abline(h=iv.est[2],lwd=2,lty=2)
	abline(v=iv.est[2],lwd=2,lty=2)
	dev.new()

	## Figure 10.10
	par(mfrow=c(1,2))
	plot(ghat.prime.noIV[id.H.noIV,2],ghat.prime.noIV[id.H.noIV,2],pch=24,cex=0.7, 
		col=1, ylab="Human-Capital Augmented Labor", 
		xlab="Human-Capital Augmented Labor", 
		bty="n",sub="a) Local Linear",
		xlim=c(-1,2),
		ylim=c(-1,2))
	points(ghat.prime.noIV[id.H.noIV,2],x.u.noIV[id.H.noIV,2],col=2, pch=24, cex=0.7)
	points(ghat.prime.noIV[id.H.noIV,2],x.l.noIV[id.H.noIV,2],col=3, pch=24, cex=0.7)
	abline(h=0)
	abline(v=0)
	abline(h=iv.est[3],lwd=2,lty=2)
	abline(v=iv.est[3],lwd=2,lty=2)

	plot(ghat.prime[id.H.IV,2],ghat.prime[id.H.IV,2],pch=24,cex=0.7, col=1, 
		ylab="Human-Capital Augmented Labor", 
		xlab="Human-Capital Augmented Labor",  
		bty="n",sub="b) Su and Ullah Local Linear",
		xlim=c(-1,2),
		ylim=c(-1,2))
	points(ghat.prime[id.H.IV,2],x.u.IV[id.H.IV,2],col=2, pch=24, cex=0.7)
	points(ghat.prime[id.H.IV,2],x.l.IV[id.H.IV,2],col=3, pch=24, cex=0.7)
	abline(h=0)
	abline(v=0)
	abline(h=iv.est[3],lwd=2,lty=2)
	abline(v=iv.est[3],lwd=2,lty=2)
	dev.new()

	## Figure 10.11
	## Plot out RTS for both models as well
	RTS.IV <- rowSums(ghat.prime)
	RTS.noIV <- rowSums(ghat.prime.noIV)

	## Trim extreme values
	id.iv <- which(RTS.IV<2 & RTS.IV >-1)
	id.noiv <- which(RTS.noIV<2 & RTS.noIV >-1)

	RTS.IV.trim <- RTS.IV[id.iv]
	RTS.noIV.trim <- RTS.noIV[id.noiv]

	RTS.seq <- seq(-1,2,length.out=1000)

	cdf.IV <- fitted(npudist(tdat=RTS.IV.trim,edat=RTS.seq,bws=0.0000001))
	cdf.noIV <- fitted(npudist(tdat=RTS.noIV.trim,edat=RTS.seq,bws=0.0000001))

	plot(RTS.seq,cdf.IV,type="l",lwd=2,
		xlab="Returns to Scale",
		ylab="Distribution",
		xlim=c(0.8,2))
	lines(RTS.seq,cdf.noIV,lty=2,lwd=2)
	legend(1.1,0.2,legend=c("Su-Ullah RTS","Local Linear RTS"),lty=c(1,2),lwd=rep(2,2))

	## without the resampling suggested in Henderson in Maasoumi (2013)
	ks.test(RTS.IV,RTS.noIV,alternative="greater")













