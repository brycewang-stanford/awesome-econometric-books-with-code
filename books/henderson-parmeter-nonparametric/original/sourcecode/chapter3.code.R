## All of the procedure code necessary for Chapter 3 - Multivariate Density Estimation 

require(minqa)

##############################################################################
## Kernel functions
##############################################################################
kk <- function(g,kernel="gaussian"){

  	if(kernel=="epanechnikov") {
    		return(ifelse(abs(g)<=1, 0.75*(1-g^2), 0))
  	}
  	if(kernel=="biweight") {
    		return(ifelse(abs(g)<=1, (15/16)*(1-g^2)^2, 0))
  	}
	if(kernel=="triweight") {
    		return(ifelse(abs(g)<=1, (35/32)*(1-g^2)^3, 0))
  	}
  	if(kernel=="gaussian") {
    		return((1/sqrt(2*pi))*exp(-0.5*g^2))
  	}
}

##############################################################################
## Convolution Kernel functions -- Needed for LSCV
##############################################################################
kbar <- function(g,kernel="gaussian"){

	ag <- abs(g)

	if(kernel=="epanechnikov") {
    			return(ifelse(ag<=2, (3/160)*(2-ag)*(g^2+6*ag+4), 0))
  	}
  	if(kernel=="biweight") {
    			return(ifelse(ag<=2, (5/3584)*(2-ag)^5*(g^4+10*ag^3+36*g^2+40*ag+16),0))
  	}
	if(kernel=="triweight") {
    			return(ifelse(ag<=2, (35/1757184)*(2-ag)^7*(5*g^6+70*ag^5+
    							404*g^4+1176*ag^3+1616*g^2+1120*ag+320),0))	
  	}
  	if(kernel=="gaussian") {
    		return((1/sqrt(4*pi))*exp(-0.25*g^2))
  	}
}

##############################################################################
## Kernel Density Estimator
##############################################################################
fhat <- function(h,x,kernel="gaussian",loo=FALSE){

	x <- as.data.frame(x)

	n <- nrow(x)
	q <- ncol(x)
	fhat <- as.numeric()
	hbar <- cumprod(h)[q]

	for (j in 1:n){

		kx <- 1

		for (jj in 1:q){

			dx <- x[,jj]-x[j,jj]
			kx <- kx*kk(dx/h[jj],kernel=kernel)

		}

		if(loo){kx[j]<-0}

		fhat[j] <- mean(kx)/hbar

	}

	return(fhat)

}

##############################################################################
## Likelihood Cross Validation Function
##############################################################################

lcv.fhat <- function(h,x,kernel="gaussian"){

	if(min(h)<0) return(.Machine$double.xmax)

	crit <- mean(log(fhat(h=h,x=x,kernel=kernel,loo=TRUE)))

	return(-crit)	## We put the minus here to minimize

}

##############################################################################
## Least Squares Cross Validation Function
##############################################################################

lscv.fhat <- function(h,x,kernel="gaussian"){

	if(min(h)<0) return(.Machine$double.xmax)

	x <- as.data.frame(x)

	n <- nrow(x)
	q <- ncol(x)

	I1 <- as.numeric()
	I2 <- as.numeric()
	crit <- as.numeric()
	hbar <- cumprod(h)[q]

	for (j in 1:n){

		kx <- 1
		kkbar <- 1

		for (jj in 1:q){

			dx <- x[,jj]-x[j,jj]
			kx <- kx*kk(dx/h[jj],kernel=kernel)
			kkbar <- kkbar*kbar(dx/h[jj],kernel=kernel)

		}

		kx[j] <- 0

		I1[j] <- mean(kkbar)/hbar
		I2[j] <- sum(kx)/((n-1)*hbar)

	}

	crit <- mean(I1-2*I2)
	
	return(crit)
	
}

##############################################################################
## Likelihood Cross Validation Optimization
##############################################################################

ucdens.bw <- function(x,method="lcv",kernel="gaussian"){

	x <- as.data.frame(x)

	q <- ncol(x)
	n <- nrow(x)

	bw.start <- 1.06*apply(x,2,sd)*n^(-1/(4+q))

	## Finding the minimum for the lscv function
	lower <- rep(0,q)
	upper <- 500*bw.start

	## Generate Random Starting Values in case of multistarting
	bw.start <- bw.start*rlnorm(q)

	if(method=="lcv"){

		bw.optim <- bobyqa(bw.start,lcv.fhat, lower, upper, 
						control = list(npt = 4*n), 
						x=x,kernel=kernel)

	}

	if(method=="lscv"){

		bw.optim <- bobyqa(bw.start,lscv.fhat, lower, upper, 
						control = list(npt = 4*n), 
						x=x,kernel=kernel)

	}

	return(bw.optim$par)

}



