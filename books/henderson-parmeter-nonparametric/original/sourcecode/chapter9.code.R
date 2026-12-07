## All of the procedure code necessary for Chapter 9 - Semiparametric regression 

	##############################################################################

	## Kernel functions

	##############################################################################

  	if(kernel=="epanechnikov") {
    		kk <- function(g) ifelse(abs(g)<=1, 0.75*(1-g^2), 0)
  	}
  	if(kernel=="biweight") {
    		kk <- function(g) ifelse(abs(g)<=1, (15/16)*(1-g^2)^2, 0)
  	}
	if(kernel=="triweight") {
    		kk <- function(g) ifelse(abs(g)<=1, (35/32)*(1-g^2)^3, 0)
  	}
  	if(kernel=="gaussian") {
    		kk <- function(g) (1/sqrt(2*pi))*exp(-0.5*g^2)
  	}

	#####################################################################

	## PLM

	#####################################################################

	## Robinson partially linear model
	plm  <- function(y,x,z,h=NULL,bw.select=rot,reg.type=lcls){

		n <- length(y)
		x <- as.matrix(x)
		z <- as.matrix(z)
		p <- ncol(x)
		q <- ncol(z)
		q1 <- q+1
		p1 <- p+1
		ones <- rep(1,n)
		ones1 <- rep(1,n-1)
		epsilon <- 0.00001

		if(is.null(reg.type)==TRUE){ 

			reg.type = "lcls" 

		}

		if(is.null(h)==FALSE){

			h <- h

		} else {

			if (bw.select=="rot"){

				h <- 1.06*sd(z)*(n^(-1/(4+q)))

			}

			if (bw.select=="lscv"){

				## LSCV - PLM
				plm.lscv <- function(h,y,x,z){
 
 					if(min(h) <= 0){
 
 						return(.Machine$double.xmax)
 
 					} else {

						y.smooth.temp <- lcls(y=y,x=z,h=h,loo=1)
						y.smooth <- y.smooth.temp[,1]

						x.smooth <- matrix(0,ncol=p,nrow=n)

						for (j in 1:p){

							x.smooth.temp <- lcls(y=x[,j],x=z,h=h,loo=1)
							x.smooth[,j] <- x.smooth.temp[,1]

						}

						beta.sp <- solve(t(x.smooth)%*%x.smooth)%*%(t(x.smooth)%*%y.smooth)

						## Differencing out x times beta
						y.diff <- y - x%*%beta.sp

						## Estimating the nonparametric component
						if(reg.type=="lcls"){

							mhat.temp <- lcls(y=y.diff,x=z,h=h,loo=1)
							mhat <- mhat.temp[,1]
						
						}

						if(reg.type=="llls"){

							mhat.temp <- llls(y=y.diff,x=z,h=h,loo=1)
							mhat <- mhat.temp[,1]

						}
 			
 						return(sum((y.diff - mhat)^2)/n)
 
 					}
 
				}

				h <- 1.06*sd(z)*(n^(-1/(4+q)))

				lower <- rep(0,q)
				upper <- 5*sd(z)
				bw.optim <- bobyqa(h,plm.lscv,lower=lower,upper=upper,control=list(npt = 4*n),y=y,x=x,z=z)	
				bw <- bw.optim$par
				h <- bw*colMeans(z)

 			}

		}

		## Start estimation here
		## Calculated smoothed y and x's
		y.smooth.temp <- lcls(y=y,x=z,h=h)
		y.smooth <- y.smooth.temp[,1]

		x.smooth <- matrix(0,ncol=p,nrow=n)

		for (j in 1:p){

			x.smooth.temp <- lcls(y=x[,j],x=z,h=h)
			x.smooth[,j] <- x.smooth.temp[,1]

		}

		beta.sp <- solve(t(x.smooth)%*%x.smooth)%*%(t(x.smooth)%*%y.smooth)

		## Differencing out x times beta
		y.diff <- y - x%*%beta.sp

		## Estimating the nonparametric component
		if(reg.type=="lcls"){

			mhat.temp <- lcls(y=y.diff,x=z,h=h)
			mhat <- mhat.temp[,1]
			beta.np <- mhat.temp[,(2:q1)]

		}

		if(reg.type=="llls"){

			mhat.temp <- llls(y=y.diff,x=z,h=h)
			mhat <- mhat.temp[,1]
			beta.np <- mhat.temp[,(2:q1)]

		}

		return.list <- list(fitted=mhat,gradient=beta.np,beta.sp=beta.sp,h=h)

		return(return.list)

	}

	#########################################################################

	## Smooth Coefficient Model

	#########################################################################

	spscm <- function(y,x,z,h=NULL,bw.select=rot,reg.type=NULL){

		n <- length(y)
		x <- as.matrix(x)
		z <- as.matrix(z)
		p <- ncol(x)
		q <- ncol(z)
		q1 <- q+1
		p1 <- p+1
		ones <- rep(1,n)
		ones1 <- rep(1,n-1)
		epsilon <- 0.00001

		if(is.null(reg.type)==TRUE){ 

			reg.type = "lcls" 

		}

		if(is.null(h)==FALSE){

			h <- h

		} else {

			if (bw.select=="rot"){

				h <- 1.06*sd(z)*(n^(-1/(4+q)))

			}

			if (bw.select=="lscv"){

				if(reg.type=="lcls"){

					lower <- rep(0,q)
					upper <- 5*sd(z)
					bw.start <- 1.06*sd(z)*(n^(-1/(4+q)))
					bw.optim <- bobyqa(bw.start,spscm.lscv,lower,upper,control=list(npt=4*n),y=y,x=x,z=z,reg.type="lcls")
					h <- bw.optim$par

				}

				if(reg.type=="llls"){

					lower <- rep(0,q)
					upper <- 5*sd(z)
					bw.start <- 1.06*sd(z)*(n^(-1/(4+q)))
					bw.optim <- bobyqa(bw.start,spscm.lscv,lower,upper,control=list(npt=4*n),y=y,x=x,z=z,reg.type="llls")
					h <- bw.optim$par

				}

			}

		}

		## Estimating the nonparametric component
		if(reg.type=="lcls"){

			mhat <- numeric(n)
			thetahat <- matrix(0,ncol=p1,nrow=0)
			gradientz <- matrix(0,ncol=q,nrow=n)

			for (j in 1:n){

			XX <- ones
			KK <- ones

			for (jj in 1:q){
       
				dz <- (z[,jj] - z[j,jj])/h[jj]
				KK <- KK*kk(dz)

			}

			for (jj in 1:p){

				xt <- x[,jj]
				XX <- cbind(XX,xt)

			}

			XK <- ones*KK

			for (jj in 1:p){

				XK <-cbind(XK,XX[,jj+1]*KK)

			}

			XK <- t(XK)

			## Ridging (if necessary)
			ridge <- 0

			while(tryCatch(as.matrix(solve(XK%*%XX+diag(rep(ridge,p1)))),
					error = function(e){
					return(matrix(FALSE,p1,p1))
					})[1,1]==FALSE) {
				ridge <- ridge + epsilon
			}

			XKX <- XK%*%XX + diag(rep(ridge,p1))
			XKXI <- solve(XKX)
			XKY <- XK%*%y

 			thetahat.estimate <- XKXI%*%XKY
			thetahat.estimate <- t(thetahat.estimate)	
			thetahat <- rbind(thetahat,thetahat.estimate)
			mhat[j] <- XX[j,]%*%t(thetahat.estimate)

			## calculating the gradient
			for (jjj in 1:q){

				KK.grad <- KK*(z[,jjj] - z[j,jjj])/(h[jjj]^2)
				XK.grad <- ones*KK.grad

				for (jj in 1:p){

					XK.grad <-cbind(XK.grad,XX[,jj+1]*KK.grad)

				}

				XK.grad <- t(XK.grad)

				XK.gradX <- XK.grad%*%XX
				XK.gradY <- XK.grad%*%y

				gradientestimate <- ((-XKXI%*%XK.gradX%*%XKXI)%*%XKY)+(XKXI%*%XK.gradY)
				gradientz[j,jjj] <- XX[j,]%*%gradientestimate
						
			}    

			}	## j loop 

		}

		if(reg.type=="llls"){

			mhat <- numeric(n)
			thetahat <- matrix(0,ncol=(p1+q*p1),nrow=0)
			gradientz <- matrix(0,ncol=q,nrow=n)

			for (j in 1:n){

			XX <- ones
			KK <- ones

			for (jj in 1:q){
       
				dz <- (z[,jj] - z[j,jj])/h[jj]
				KK <- KK*kk(dz)

			}

			for (jj in 1:p){

				xt <- x[,jj]
				XX <- cbind(XX,xt)

			}

			## these extra loops are what makes it LLLS
			for (jjj in 1:q){

				xt <- ones*(z[,jjj]-z[j,jjj])
				XX <- cbind(XX,xt)

				for (jj in 1:p){

					xt <- x[,jj]*(z[,jjj] - z[j,jjj])
					XX <- cbind(XX,xt)

				}
			}

			col.XX <- ncol(XX)
			col.XX.1 <- col.XX - 1

			XK <- ones*KK

			for (jj in 1:col.XX.1){

				XK <-cbind(XK,XX[,jj+1]*KK)

			}

			XK <- t(XK)

			## Ridging (if necessary)
			ridge <- 0

			while(tryCatch(as.matrix(solve(XK%*%XX+diag(rep(ridge,col.XX)))),
					error = function(e){
					return(matrix(FALSE,col.XX,col.XX))
					})[1,1]==FALSE) {
				ridge <- ridge + epsilon
			}

			XKX <- XK%*%XX + diag(rep(ridge,col.XX))
			XKXI <- solve(XKX)
			XKY <- XK%*%y

 			thetahat.estimate <- XKXI%*%XKY
			thetahat.estimate <- t(thetahat.estimate)	
			thetahat <- rbind(thetahat,thetahat.estimate)
			mhat[j] <- XX[j,(1:p1)]%*%thetahat.estimate[1:p1]

			for (jjj in 1:q){
				lower1 <- (jjj*p1) + 1
				upper1 <- (jjj+1)*p1
				gradientz[j,jjj] <- XX[j,(1:p1)]%*%thetahat.estimate[lower1:upper1]
			}

			}  ## j loop

		}	

		return.list <- list(fitted=mhat,gradientx=thetahat[,2:p1],gradientz=gradientz,h=h)

		return(return.list)

	}

	###########################################################################

	## Code for Ichimura

	###########################################################################

	## In this code we will do both estimation and cross-validation
	ichimura <- function(y,x,h=NULL,bw.select=rot){

		n <- length(y)
		x <- as.matrix(x)
		q <- ncol(x)
		q1 <- q+1
		ones <- rep(1,n)
		ones1 <- rep(1,n-1)
		epsilon <- 0.00001

		if(is.null(h)==FALSE){

			h <- h
			beta.ols <- solve(t(x)%*%x)%*%(t(x)%*%y)
			yhat.ols <- x%*%beta.ols
			
			## Estimate the model here for beta
			beta.optim <- bobyqa(beta.ols,ichimura.beta,control=list(npt=4*n),y=y,x=x,h=h)
			beta.ichimura <- beta.optim$par
			
			## Estimate the conditional mean
			thetahat <- numeric(n)
			gradient.ichimura <- matrix(0,n,q)
			x.beta <- x%*%beta.ichimura
			
			for(j in 1:n){
			  
			  dx <- (x.beta[-j] - x.beta[j])/h
			  KK <- kk(dx)
			  
			  ## Ridging for the conditional mean estimate
			  ridge <-0
			  if (sum(KK) < epsilon) { ridge <- epsilon }
			  thetahat[j] <- sum(y[-j]*KK)/(sum(KK)+ridge)
			  
			  ## Gradient Estimation
			  for (jj in 1:q){
			    
			    KK.grad <- beta.ichimura[jj]*KK*(x.beta[-j] - x.beta[j])/(h^2)
			    gradient.ichimura[j,jj] <- beta.ichimura[jj]*solve(sum(KK)^2)*(sum(y[-j]*KK.grad)*sum(KK)-sum(y[-j]*KK)*sum(KK.grad))
			    
			  }
			  
			}

		} else {

			if (bw.select=="rot"){

				beta.ols <- solve(t(x)%*%x)%*%(t(x)%*%y)
				yhat.ols <- x%*%beta.ols
				h <- 1.06*sd(yhat.ols)*(n^(-.2))

				## Estimate the model here for beta
				beta.optim <- bobyqa(beta.ols,ichimura.beta,control=list(npt=4*n),y=y,x=x,h=h)
				beta.ichimura <- beta.optim$par

				## Estimate the conditional mean
				thetahat <- numeric(n)
				gradient.ichimura <- matrix(0,n,q)
				x.beta <- x%*%beta.ichimura
	
				for(j in 1:n){

      				dx <- (x.beta[-j] - x.beta[j])/h
					KK <- kk(dx)

					## Ridging for the conditional mean estimate
					ridge <-0
					if (sum(KK) < epsilon) { ridge <- epsilon }
					thetahat[j] <- sum(y[-j]*KK)/(sum(KK)+ridge)

					## Gradient Estimation
					for (jj in 1:q){

						KK.grad <- beta.ichimura[jj]*KK*(x.beta[-j] - x.beta[j])/(h^2)
						gradient.ichimura[j,jj] <- beta.ichimura[jj]*solve(sum(KK)^2)*(sum(y[-j]*KK.grad)*sum(KK)-sum(y[-j]*KK)*sum(KK.grad))

					}

				}
				
			}

			if (bw.select=="lscv"){

				## need to fix this to do Ichimura - put whole code here
				beta.ols <- solve(t(x)%*%x)%*%(t(x)%*%y)
				yhat.ols <- x%*%beta.ols

				# upper and lower only needed for h, but take away for beta
				lower <- c(0,rep(-Inf,q))
				upper <- c(5*sd(yhat.ols),rep(Inf,q))
				beta.start <- 1.06*sd(yhat.ols)*(n^(-.2))
				beta.start <- rbind(beta.start,beta.ols)
				beta.optim <- bobyqa(beta.start,ichimura.beta.h,lower,upper,control=list(npt=4*n),y=y,x=x)
				h <- beta.optim$par[1]
				beta.ichimura <- beta.optim$par[2:q1]

				## Estimate the conditional mean
				thetahat <- numeric(n)
				gradient.ichimura <- matrix(0,n,q)
				x.beta <- x%*%beta.ichimura
	
				for(j in 1:n){

      				dx <- (x.beta[-j] - x.beta[j])/h
					KK <- kk(dx)

					## Ridging for the conditional mean estimate
					ridge <-0
					if (sum(KK) < epsilon) { ridge <- epsilon }
					thetahat[j] <- sum(y[-j]*KK)/(sum(KK)+ridge)

					## Gradient Estimation
					for (jj in 1:q){

						KK.grad <- beta.ichimura[jj]*KK*(x.beta[-j] - x.beta[j])/(h^2)
						gradient.ichimura[j,jj] <- beta.ichimura[jj]*solve(sum(KK)^2)*(sum(y[-j]*KK.grad)*sum(KK)-sum(y[-j]*KK)*sum(KK.grad))

					}

				}

			}

		}

		## need to define the gradient here
		return.list <- list(fitted=thetahat,beta=beta.ichimura,gradient=gradient.ichimura,h=h)

		return(return.list)

	}

	## Objective function when bandwidth - h - is known
	ichimura.beta <- function(beta.rot,y,x,h) {

		n <- length(y)
		x <- as.matrix(x)
		epsilon <- 0.00001

		thetahat <- numeric(n)
		x.beta <- x%*%beta.rot
	
		for(j in 1:n){

      		dx <- (x.beta[-j] - x.beta[j])/h
			KK <- kk(dx)

			## Ridging
			ridge <-0
			if (sum(KK) < epsilon) { ridge <- epsilon }
			thetahat[j] <- sum(y[-j]*KK)/(sum(KK)+ridge)

		}

		return(sum((y - thetahat)^2)/n)

	}

	## Objective function when bandwidth - h - is known
	ichimura.beta.h <- function(beta.rot,y,x) {

		n <- length(y)
		x <- as.matrix(x)
		q <- ncol(x)
		q1 <- q+1
		epsilon <- 0.00001

		thetahat <- numeric(n)
		x.beta <- x%*%beta.rot[2:q1]
	
		for(j in 1:n){

      		dx <- (x.beta[-j] - x.beta[j])/beta.rot[1]
			KK <- kk(dx)

			## Ridging
			ridge <-0
			if (sum(KK) < epsilon) { ridge <- epsilon }
			thetahat[j] <- sum(y[-j]*KK)/(sum(KK)+ridge)

		}

		return(sum((y - thetahat)^2)/n)

	}

	####################################

	## Additive (Kim, Linton and Hengartner, 1999; Ozabaci and Henderson, 2014)

	####################################

	## Code is taken directly from Ozabaci and Henderson, 2014
	## Adapted from the original code written by Deniz Ozabaci
	additive <- function(y,x,h1=NULL,h2=NULL,reg.type=NULL){
  
 		n <- length(y)
  		x <- as.matrix(x)
  		q <- ncol(x)
  		ones <- rep(1,n)
  		epsilon <- 0.00001
  
  		if(is.null(reg.type)==TRUE){ 
    
    			reg.type = "lcls" 
    
  		}
  
  		if(is.null(h1)==TRUE){
    
    			h1 <- 0.50*apply(x,2,sd)*(n^(-.2))
    
  		}
  
  		if(is.null(h2)==TRUE){
    
   			 h2 <- 0.50*apply(x,2,sd)*(n^(-.2))
    
  		}
  
  		jointf <- kdensity(x=x,bw=h1)$est.den
  
  		leaveoutf <- matrix(0,n,q)
  		gamma1 <- matrix(0,n,q)
  		mhat.first <- matrix(0,n,1)
  
  		## first stage - need each leave-one-variable out and each joint density
  		for (jj in 1:q){
    
    			leaveoutf[,jj] <- kdensity(x=x[,-jj],bw=h1[-jj])$est.den
    
    			KK.store <- matrix(0,n,n)
    
    			## n by n kernel matrix can be used later
    			for (j in 1:n){
      
      			dx <- (x[,jj] - x[j,jj])/h1[jj]
      			KK.store[,j] <- kk(dx)
      			KK.store[,j] <- KK.store[,j]*leaveoutf[,jj]*y/jointf
      
    			}
    
    			gamma1[,jj] <- solve(n*h1[jj])*colSums(KK.store)
    			mhat.first <- mhat.first + gamma1[,jj]
    
  		}
  
  		## second stage
  		y2step <- matrix(0,n,q)

  		for (jj in 1:q){
    
    			y2step[,jj] <- y - mhat.first + gamma1[,jj]
    
  		}
  
  		mhat1 <- matrix(0,n,q)
  		betahat <- matrix(0,n,q)

  		for (jj in 1:q){

    			if(reg.type=="lcls"){

      			lcls.est <- lcls(y=as.matrix(y2step[,jj]),x=as.matrix(x[,jj]),h=h2[jj])
      			mhat1[,jj] <- lcls.est[,1]
      			betahat[,jj] <- lcls.est[,2]
    		}
    
    			if(reg.type=="llls"){
      
      			llls.est <- llls(y=as.matrix(y2step[,jj]),x=as.matrix(x[,jj]),h=h2[jj])
      			mhat1[,jj] <- llls.est[,1]
      			betahat[,jj] <- llls.est[,2]
      
    			}
  
  		}

 		mhat <- mean(y)

  		for (jj in 1:q){
    
    			mhat <- mhat + mhat1[,jj]
    
  		}
  
  		return.list <- list(fitted=mhat,fittedx=mhat1,gradient=betahat,h1=h1,h2=h2)
  
  		return(return.list)
  
	}

	#####################################

	## Bandwidth Selection

	#####################################

	## LSCV - SPSCM
	spscm.lscv <- function(h,y,x,z,reg.type=NULL){

		if(is.null(reg.type)==TRUE){ 

			reg.type = "lcls" 

		}
 
 		if(min(h) <= 0){
 
 			return(.Machine$double.xmax)
 
 		} else {

			n <- length(y)
			x <- as.matrix(x)
			z <- as.matrix(z)
			p <- ncol(x)
			q <- ncol(z)
			q1 <- q+1
			p1 <- p+1
			ones1 <- rep(1,n-1)

			## Estimating the nonparametric component
			if(reg.type=="lcls"){

				mhat <- numeric(n)

				for (j in 1:n){

					XX <- ones1
					KK <- ones1

					for (jj in 1:q){
       
						dz <- (z[-j,jj] - z[j,jj])/h[jj]
						KK <- KK*kk(dz)

					}

					for (jj in 1:p){

						xt <- x[-j,jj]
						XX <- cbind(XX,xt)

					}

					XK <- ones1*KK

					for (jj in 1:p){

						XK <-cbind(XK,XX[,jj+1]*KK)

					}

					XK <- t(XK)

					## Ridging (if necessary)
					ridge <- 0

					while(tryCatch(as.matrix(solve(XK%*%XX+diag(rep(ridge,p1)))),
							error = function(e){
							return(matrix(FALSE,p1,p1))
							})[1,1]==FALSE) {
						ridge <- ridge + epsilon
					}

					XKX <- XK%*%XX + diag(rep(ridge,p1))
					XKXI <- solve(XKX)
					XKY <- XK%*%y[-j]

 					thetahat.estimate <- XKXI%*%XKY
					mhat[j] <- c(1,x[j,])%*%thetahat.estimate

				}	## j loop 

			}

			if(reg.type=="llls"){

				mhat <- numeric(n)

				for (j in 1:n){

					XX <- ones1
					KK <- ones1

					for (jj in 1:q){
       
						dz <- (z[-j,jj] - z[j,jj])/h[jj]
						KK <- KK*kk(dz)

					}

					for (jj in 1:p){

						xt <- x[-j,jj]
						XX <- cbind(XX,xt)

					}

					## these extra loops are what makes it LLLS
					for (jjj in 1:q){

						xt <- ones1*(z[-j,jjj]-z[j,jjj])
						XX <- cbind(XX,xt)

						for (jj in 1:p){

							xt <- x[-j,jj]*(z[-j,jjj] - z[j,jjj])
							XX <- cbind(XX,xt)

						}
					}

					col.XX <- ncol(XX)
					col.XX.1 <- col.XX - 1

					XK <- ones1*KK

					for (jj in 1:col.XX.1){

						XK <-cbind(XK,XX[,jj+1]*KK)

					}

					XK <- t(XK)

					## Ridging (if necessary)
					ridge <- 0

					while(tryCatch(as.matrix(solve(XK%*%XX+diag(rep(ridge,col.XX)))),
							error = function(e){
							return(matrix(FALSE,col.XX,col.XX))
							})[1,1]==FALSE) {
						ridge <- ridge + epsilon
					}

					XKX <- XK%*%XX + diag(rep(ridge,col.XX))
					XKXI <- solve(XKX)
					XKY <- XK%*%y[-j]

 					thetahat.estimate <- XKXI%*%XKY
					thetahat.estimate <- t(thetahat.estimate)	
					mhat[j] <- c(1,x[j,])%*%thetahat.estimate[1:p1]

				}	## j loop 
			}
 			
 			return(sum((y - mhat)^2)/n)
 
 		}
 
	}













