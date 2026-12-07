## All of the procedure code necessary for Chapter 8 - Regression with discrete covariates

##############################################################################

## Kernel functions

##############################################################################

	## Continuous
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

	## Unordered
	kku <- function(g,lam) ifelse(g==0,1,lam)

	## Ordered
	kko <- function(g,lam) ifelse(g==0,1,lam^abs(g)) 

###############################################################################

## Regression types (LCLS and LLLS)

###############################################################################

	## LCLS (loo = 0 -> leave-one-out estimator)
	## loo = 0 by default and you only need to specify if you want a loo
	lcls.discrete <- function(y,x,data.type,h,loo=0){

		n <- length(y)
		x <- as.matrix(x)
		q <- ncol(x)
			
		q1 <- q+1
		ones <- rep(1,n)
		ones1 <- rep(1,n-1)
		epsilon <- 0.00001

		thetahat <- matrix(0,ncol=q1,nrow=n)

		for(j in 1:n){ 

 			if (loo==1){

				KK <- ones1
 
				for (jj in 1:q){

					if(data.type[jj]==0){				
					
						dx <- (x[-j,jj] - x[j,jj])/h[jj]
						KK <- KK*kk(dx)

					}

					if(data.type[jj]==1){

						dx <- (x[-j,jj] - x[j,jj])
						KK <- KK*kku(dx,h[jj])

					}

					if(data.type[jj]==2){

						dx <- (x[-j,jj] - x[j,jj])
						KK <- KK*kko(dx,h[jj])	

					}

				}

				thetahat[j,1] <- sum(y[-j]*KK)/sum(KK)

 			} else {

				KK <- ones

				for (jj in 1:q){

					if(data.type[jj]==0){				
					
						dx <- (x[,jj] - x[j,jj])/h[jj]
						KK <- KK*kk(dx)

					}
       
					if(data.type[jj]==1){

						dx <- (x[,jj] - x[j,jj])
						KK <- KK*kku(dx,h[jj])

					}

					if(data.type[jj]==2){

						dx <- (x[,jj] - x[j,jj])
						KK <- KK*kko(dx,h[jj])	

					}

				}

				thetahat[j,1] <- sum(y*KK)/sum(KK)

				dkdx <- matrix(0,ncol=q,nrow=n)

				for (jj in 1:q){

					if(data.type[jj]==0){			
					
						dx2 <- (x[,jj] - x[j,jj])/(h[jj]^2)
						dkdx[,jj] <- KK*dx2

					}

					if(data.type[jj]==1){

						dx <- (x[,jj] - x[j,jj])
						KK <- KK*kku(dx,h[jj])

					}

					if(data.type[jj]==2){

						dx <- (x[,jj] - x[j,jj])
						KK <- KK*kko(dx,h[jj])	

					}

				}

			}


			## Do not do gradients for loo because we only use it for bandwidth selection
			if (loo==0){

				for (jj in 1:q){

					if(data.type[jj]==0){				
					
						thetahat[j,jj+1] <- ((sum(y*dkdx[,jj])*sum(KK)) - (sum(y*KK)*sum(dkdx[,jj])))/((sum(KK))^2)

					}


					if(data.type[jj]==1){

						if(x[j,jj] - min(x[,jj])!=0){

							temp.KK <- KK
							temp.KK[j] <- temp.KK[j]*kku((x[j,jj] - min(x[,jj])),h[jj])/kku((x[j,jj] - x[j,jj]),h[jj])

							thetahat[j,jj+1] <- thetahat[j,1] - sum(y*temp.KK)/sum(temp.KK)

						}

					}

					if(data.type[jj]==2){

						if(x[j,jj] - min(x[,jj])!=0){

							temp.KK <- KK
							temp.KK[j] <- temp.KK[j]*kko((x[j,jj] - min(x[,jj])),h[jj])/kko((x[j,jj] - x[j,jj]),h[jj])

							thetahat[j,jj+1] <- thetahat[j,1] - sum(y*temp.KK)/sum(temp.KK)

						}

					}

				}

			}

		}

		return.list <- list(fitted=thetahat[,1],gradient=thetahat[,2:q1],h=h)

		return(return.list)

	}

	## LLLS (loo = 0 -> leave-one-out estimator)
	## loo = 0 by default and you only need to specify if you want a loo
	llls.discrete <- function(y,x,data.type,h,loo=0){

		n <- length(y)
		x <- as.matrix(x)
		q <- ncol(x)
		qc <- length(subset(data.type,data.type==0))

		q1 <- q+1
		qc1 <- qc+1
		ones <- rep(1,n)
		ones1 <- rep(1,n-1)
		qc.zero <- c(1,rep(0,qc))
		epsilon <- 0.00001

		thetahat <- matrix(0,n,q1)

		for(j in 1:n){ 

 			if (loo==1){

				XX <- ones1
				KK <- ones1
 
				for (jj in 1:q){
       
					if(data.type[jj]==0){				
					
						dx <- (x[-j,jj] - x[j,jj])/h[jj]
						KK <- KK*kk(dx)

						xt <- x[-j,jj] - x[j,jj]
						XX <- cbind(XX,xt)

					}

					if(data.type[jj]==1){

						dx <- (x[-j,jj] - x[j,jj])
						KK <- KK*kku(dx,h[jj])

					}

					if(data.type[jj]==2){

						dx <- (x[-j,jj] - x[j,jj])
						KK <- KK*kko(dx,h[jj])	

					}

				}

				XK <- ones1*KK

				cntxx <- 2

				for (jj in 1:q){

					if(data.type[jj]==0){	

						XK <-cbind(XK,XX[,cntxx]*KK)

						cntxx <- cntxx + 1

					}

				}

 
 			} else {

				XX <- ones
				KK <- ones

				for (jj in 1:q){
       
					if(data.type[jj]==0){				
					
						dx <- (x[,jj] - x[j,jj])/h[jj]
						KK <- KK*kk(dx)

						xt <- x[,jj] - x[j,jj]
						XX <- cbind(XX,xt)

					}

					if(data.type[jj]==1){

						dx <- (x[,jj] - x[j,jj])
						KK <- KK*kku(dx,h[jj])

					}

					if(data.type[jj]==2){

						dx <- (x[,jj] - x[j,jj])
						KK <- KK*kko(dx,h[jj])	

					}

				}

				XK <- ones*KK

				## dimension of XX is qc, not q
				cntxx <- 2

				for (jj in 1:q){

					if(data.type[jj]==0){	

						XK <-cbind(XK,XX[,cntxx]*KK)

						cntxx <- cntxx + 1

					}

				}

			}

			XK <- t(XK)

			## Ridging (if necessary)
			ridge <- 0

			while(tryCatch(as.matrix(solve(XK%*%XX+diag(rep(ridge,qc1)))),
					error = function(e){
					return(matrix(FALSE,qc1,qc1))
					})[1,1]==FALSE) {
				ridge <- ridge + epsilon
			}

			XKX <- XK%*%XX + diag(rep(ridge,qc1))
			XKXI <- solve(XKX)

			if (loo==1){

				XKY <- XK%*%y[-j]

			} else {

				XKY <- XK%*%y

			}

 	      	thetahat.estimate <- XKXI%*%XKY	

			## Expanding the matrix so that I can also put in discrete	
			thetahat[j,1] <- thetahat.estimate[1]

			## Gradient estimates for discrete -- only for estimation, not bw selection
			if (loo==0){

				jjj <- 2

				for (jj in 1:q){

					if(data.type[jj]==0){

						thetahat[j,jj+1] <- thetahat.estimate[jjj]

						jjj <- jjj + 1

					}

					if(data.type[jj]==1){

						if(x[j,jj] - min(x[,jj])!=0){

							temp.KK <- KK[j]*kku((x[j,jj] - min(x[,jj])),h[jj])/kku((x[j,jj] - x[j,jj]),h[jj])

							temp.XK <- XK
							temp.XK[,j] <- temp.XK[,j]*temp.KK/KK[j]

							## Ridging (if necessary)
							ridge <- 0

							while(tryCatch(as.matrix(solve(temp.XK%*%XX+diag(rep(ridge,qc1)))),
								error = function(e){
								return(matrix(FALSE,qc1,qc1))
								})[1,1]==FALSE) {
								ridge <- ridge + epsilon
							}

							temp.XKX <- temp.XK%*%XX + diag(rep(ridge,qc1))
							temp.XKXI <- solve(temp.XKX)

							temp.XKY <- temp.XK%*%y	

							thetahat[j,jj+1] <- thetahat[j,1] - qc.zero%*%temp.XKXI%*%temp.XKY

						}

					}

					if(data.type[jj]==2){

						if(x[j,jj] - min(x[,jj])!=0){

							temp.KK <- KK[j]*kko((x[j,jj] - min(x[,jj])),h[jj])/kko((x[j,jj] - x[j,jj]),h[jj])

							temp.XK <- XK
							temp.XK[,j] <- temp.XK[,j]*temp.KK/KK[j]

							## Ridging (if necessary)
							ridge <- 0

							while(tryCatch(as.matrix(solve(temp.XK%*%XX+diag(rep(ridge,qc1)))),
								error = function(e){
								return(matrix(FALSE,qc1,qc1))
								})[1,1]==FALSE) {
								ridge <- ridge + epsilon
							}

							temp.XKX <- temp.XK%*%XX + diag(rep(ridge,qc1))
							temp.XKXI <- solve(temp.XKX)

							temp.XKY <- temp.XK%*%y	

							thetahat[j,jj+1] <- thetahat[j,1] - qc.zero%*%temp.XKXI%*%temp.XKY

						}

					}

				}

			}

		}

		return.list <- list(fitted=thetahat[,1],gradient=thetahat[,2:q1],h=h)

		return(return.list)

	}

############################################################################

## Bandwidth Selectors (LSCV for LCLS and LLLS)

############################################################################

	## LSCV - LCLS
	lcls.lscv.discrete <- function(h,y,x,data.type){

		x <- as.matrix(x)
 
 		if(min(h) <= 0){
 
 			return(.Machine$double.xmax)
 
 		} else {

			thetahat.loo<-lcls.discrete(y,x,data.type,h,loo=1)
     			mhat<-thetahat.loo$fitted
 			
 			return(sum((y - mhat)^2)/n)
 
 		}
 
 	}

	## LSCV - LLLS
	llls.lscv.discrete <- function(h,y,x,data.type){

		x <- as.matrix(x)
 
 		if(min(h) <= 0){
 
 			return(.Machine$double.xmax)
 
 		} else {

			thetahat.loo<-llls.discrete(y,x,data.type,h,loo=1)
     			mhat<-thetahat.loo$fitted
 			
 			return(sum((y - mhat)^2)/n)
 
 		}
 
 	}

############################################################################

## Testing 

############################################################################

	## Hsiao, Li and Racine (2007) Test
	## For OLS estimation
	## Do not include a column of ones (intercept included already)
	## If you want higher-order terms, you need to specify the full matrix in x.p
	hlr.ls <- function(y,x,data.type,x.p=NULL,bw=NULL,nb){

		n <- length(y)
		x <- as.matrix(x)
		q <- ncol(x)
		qc <- length(subset(data.type,data.type==0))
		ones <- rep(1,n)

		if(is.null(x.p)==TRUE){
			x.p<-x
		}
 
		## Estimate bandwidths if not given
		if(is.null(bw)==TRUE){

			## Rule of Thumb
			bw.start <- rep(0.5,q)

			for (j in 1:q){

				if(data.type[jj]==0){

					bw.start[j] <- 1.06*sd(x[,j])*n^(-1/(4+qc))

				}

			}

			lower <- rep(0,q)
			upper <- rep(1,q)
			for (j in 1:q){ 
				if(data.type[j]==0){
					upper[j] <- 5*sd(x[j])
				}
			}
			bw.optim <- bobyqa(bw.start,lcls.lscv.discrete,lower,upper,control = list(npt = 4*n),y=y,x=x,data.type=data.type)
 	
			bw <- bw.optim$par
			bw <- bw

		}

		## Parametric Estimation
		p.m <- lm(y~x.p)
		p.fitted <- fitted(p.m)
		p.resid <- residuals(p.m) 
 
		## Centered residuals
		p.resid.c <- p.resid - mean(p.resid)

		## Calculate test statistic
		## Creating and storing the kernel matricies
		KK.store <- matrix(0,nrow=n,ncol=n)

		## starting the loop for the storage
		for (j in 1:n){

			KK <- ones

			for (jj in 1:q){
       
				if(data.type[jj]==0){				
					
					dx <- (x[,jj] - x[j,jj])/bw[jj]
					KK <- KK*kk(dx)

				}
       
				if(data.type[jj]==1){

					dx <- (x[,jj] - x[j,jj])
					KK <- KK*kku(dx,bw[jj])

				}

				if(data.type[jj]==2){

					dx <- (x[,jj] - x[j,jj])
					KK <- KK*kko(dx,bw[jj])	

				}

			}

			KK.store[,j] <- KK
		
		}

		## creating product bandwidths
		bw.prod <- 1

		for (j in 1:q){

			if(data.type[j]==0){
				bw.prod <- bw.prod*bw[j]
			}
		
		}

		## Calculating the test statistics
		e.store <- numeric(n)
		e2.store <- numeric(n)
	
		for (j in 1:n){

			temp.store <- KK.store[j,]
			temp.store[j] <- 0

			e.store[j] <- sum(p.resid*temp.store)
			e2.store[j] <- sum(p.resid^2*temp.store^2)

		}

		## scaled and non-scaled test statitics
		tstat.un <- solve(n*(n-1)*bw.prod)*(sum(p.resid*e.store))
		sn <- 2*solve(n*(n-1)*bw.prod)*(sum(p.resid^2*e2.store))
		tstat.norm <- n*sqrt(bw.prod)*tstat.un/sqrt(sn)

		## Bootstrap test statistic
		boot.tstat.un <- numeric(nb)
		boot.tstat.norm <- numeric(nb)

		for (jj in 1:nb){

    			## Wild bootstrap
			unif <- runif(length(p.resid),0,1)

			a <- (1-sqrt(5))/2
			prob.a <- (sqrt(5)+1)/(2*sqrt(5))
			b <- (1+sqrt(5))/2

			p.resid.boot <- ifelse(unif <= prob.a, a*p.resid.c, b*p.resid.c)

    			y.star <- p.fitted + p.resid.boot

			## Parametric Estimation
			p.m <- lm(y.star~x.p)
			p.resid.star <- residuals(p.m) 

			## Calculate the test statistic
			e.store <- numeric(n)
			e2.store <- numeric(n)
	
			for (j in 1:n){

				temp.store <- KK.store[j,]
				temp.store[j] <- 0

				e.store[j] <- sum(p.resid.star*temp.store)
				e2.store[j] <- sum(p.resid.star^2*temp.store^2)

			}
		
			boot.tstat.un[jj] <- solve(n*(n-1)*bw.prod)*(sum(p.resid.star*e.store))
			sn <- 2*solve(n*(n-1)*bw.prod)*(sum(p.resid.star^2*e2.store))
			boot.tstat.norm[jj] <- n*sqrt(bw.prod)*boot.tstat.un[jj]/sqrt(sn)

		}

		## Calculate p-value
		rank.tstat.un <- rank(c(tstat.un,boot.tstat.un))
		rank.tstat.norm <- rank(c(tstat.norm,boot.tstat.norm))

		## p-values
		p.value.un <- 1-(rank.tstat.un[1]/(nb+1))
		p.value.norm <- 1-(rank.tstat.norm[1]/(nb+1))

		## Listing items to send back
		return.list <- list(tstat.un=tstat.un,tstat.norm=tstat.norm,p.value.un=p.value.un,
						p.value.norm=p.value.norm,boot.tstat.un=boot.tstat.un,
						boot.tstat.norm=boot.tstat.norm,bw=bw,nb=nb)

		return(return.list)

	}

	## Test for significance of continious regressors in presence of discrete
	## Options for LLLS estimation are available in the code, but not commended as theory will not hold
	lv.discrete <- function(y,x,w,data.type.x,data.type.w,np.est=NULL,bw.x=NULL,bw.w=NULL,nb){

		n <- length(y)
		x <- as.matrix(x)
		q <- ncol(x)
		qc.x <- length(subset(data.type.x,data.type==0))
		w <- as.matrix(w)	
		qw <- ncol(w)
		qc.w <- length(subset(data.type.w,data.type==0))
		ones <- rep(1,n)
 
		if(is.null(np.est)==TRUE){
			np.est = "lcls"
		}

 
		## Estimate bandwidths for x if not given
		if(is.null(bw.x)==TRUE){

			## Rule of Thumb
			bw.start <- rep(0.5,q)

			for (j in 1:q){

				if(data.type.x[j]==0){

					bw.start[j] <- 1.06*sd(x[,j])*n^(-1/(4+qc.x))

				}

			}

			lower <- rep(0,q)
			upper <- rep(1,q)

			for (j in 1:q){ 
				if(data.type.x[j]==0){
					upper[j] <- 5*sd(x[,j])
				}
			}

  			if(np.est=="lcls") {
				bw.optim <- bobyqa(bw.start,lcls.lscv.discrete,lower,upper,control = list(npt = 4*n),y=y,x=x,data.type=data.type.x)
			}
  			if(np.est=="llls") {
				bw.optim <- bobyqa(bw.start,llls.lscv.discrete,lower,upper,control = list(npt = 4*n),y=y,x=x,data.type=data.type.x)
			}

			bw <- bw.optim$par
			bw.x <- bw


		}

		bw.x <- bw.x


		## Estimate bandwidths for w if not given
		if(is.null(bw.w)==TRUE){

			## Rule of Thumb
			bw.start <- rep(0.5,qw)

			for (j in 1:qw){

				if(data.type.w[j]==0){

					bw.start[j] <- 1.06*sd(w[,j])*n^(-1/(4+qc.w))

				}

			}

			lower <- rep(0,qw)
			upper <- rep(1,qw)

			for (j in 1:qw){ 
				if(data.type.w[j]==0){
					upper[j] <- 5*sd(w[,j])
				}
			}

  			if(np.est=="lcls") {
				bw.optim <- bobyqa(bw.start,lcls.lscv.discrete,lower,upper,control = list(npt = 4*n),y=y,x=w,data.type=data.type.w)
			}
  			if(np.est=="llls") {
				bw.optim <- bobyqa(bw.start,llls.lscv.discrete,lower,upper,control = list(npt = 4*n),y=y,x=w,data.type=data.type.w)
			}

			bw <- bw.optim$par
			bw.w <- bw

		}

		bw.w <- bw.w

		## Restricted model estimation
  		if(np.est=="lcls") {
			np.model <- lcls.discrete(y=y,x=w,data.type=data.type.w,h=bw.w,loo=1)
			np.fitted <- np.model$fitted
			np.resid <- y - np.fitted
  		}
  		if(np.est=="llls") {
			np.model <- llls.discrete(y=y,x=w,data.type=data.type.w,h=bw.w,loo=1)
			np.fitted <- np.model$fitted
			np.resid <- y - np.fitted
  		}

		## Centered residuals
		np.resid.c <- np.resid - mean(np.resid)

		## Calculate test statistic
		## Creating and storing the kernel matricies
		KK.store <- matrix(0,nrow=n,ncol=n)
		KK.store.w <- matrix(0,nrow=n,ncol=n)

		## starting the loop for the storage (x and w)
		for (j in 1:n){

			KK <- ones

			for (jj in 1:q){
       
				if(data.type.x[jj]==0){				
					
					dx <- (x[,jj] - x[j,jj])/bw.x[jj]
					KK <- KK*kk(dx)

				}

				if(data.type.x[jj]==1){

					dx <- (x[,jj] - x[j,jj])
					KK <- KK*kku(dx,bw.x[jj])

				}

				if(data.type.x[jj]==2){

					dx <- (x[,jj] - x[j,jj])
					KK <- KK*kko(dx,bw.x[jj])	

				}

			}

			KK.store[,j] <- KK

			KK <- ones

			for (jj in 1:qw){

				if(data.type.w[jj]==0){				
					
					dx <- (w[,jj] - w[j,jj])/bw.w[jj]
					KK <- KK*kk(dx)

				}

				if(data.type.w[jj]==1){

					dx <- (w[,jj] - w[j,jj])
					KK <- KK*kku(dx,bw.w[jj])

				}

				if(data.type.w[jj]==2){

					dx <- (w[,jj] - w[j,jj])
					KK <- KK*kko(dx,bw.w[jj])	

				}

			}

			KK.store.w[,j] <- KK
			KK.store.w[j,j] <- 0	# leave-one-out
		
		}

		## creating product bandwidths
		bw.prod <- 1
		bw.prod.w <- 1

		for (j in 1:q){
			if(data.type.x[j]==0){
				bw.prod <- bw.prod*bw.x[j]
			}
		}
		for (j in 1:qw){
			if(data.type.w[j]==0){
				bw.prod.w <- bw.prod.w*bw.w[j]
			}
		}

		## Estimating the density f_w (leave-one-out)
		fw <- solve((n-1)*bw.prod.w)*colSums(KK.store.w)

		## Calculating the test statistics
		e.store <- numeric(n)
		e2.store <- numeric(n)
	
		for (j in 1:n){

			temp.store <- KK.store[j,]
			temp.store[j] <- 0

			e.store[j] <- sum(np.resid*fw*temp.store)
			e2.store[j] <- sum(np.resid^2*fw^2*temp.store^2)

		}

		## scaled and non-scaled test statitics
		tstat.un <- solve(n*(n-1)*bw.prod)*(sum(np.resid*fw*e.store))
		sn <- 2*solve(n*(n-1)*bw.prod)*(sum(np.resid^2*fw^2*e2.store))
		tstat.norm <- n*sqrt(bw.prod)*tstat.un/sqrt(sn)

		## Bootstrap test statistic
		boot.tstat.un <- numeric(nb)
		boot.tstat.norm <- numeric(nb)

		for (jj in 1:nb){

    			## Wild bootstrap
			unif <- runif(length(np.resid),0,1)

			a <- (1-sqrt(5))/2
			prob.a <- (sqrt(5)+1)/(2*sqrt(5))
			b <- (1+sqrt(5))/2

			np.resid.boot <- ifelse(unif <= prob.a, a*np.resid.c, b*np.resid.c)

    			y.star <- np.fitted + np.resid.boot

			## Restricted model estimation
  			if(np.est=="lcls") {
				np.model <- lcls.discrete(y=y.star,x=w,data.type=data.type.w,h=bw.w,loo=1)
				np.resid.star <- y.star - np.model$fitted
  			}
  			if(np.est=="llls") {
				np.model <- llls.discrete(y=y.star,x=w,data.type=data.type.w,h=bw.w,loo=1)
				np.resid.star <- y.star - np.model$fitted
  			}
  
			## Calculate the test statistic
			e.store <- numeric(n)
			e2.store <- numeric(n)
	
			for (j in 1:n){

				temp.store <- KK.store[j,]
				temp.store[j] <- 0

				e.store[j] <- sum(np.resid.star*fw*temp.store)
				e2.store[j] <- sum(np.resid.star^2*fw^2*temp.store^2)

			}
		
			boot.tstat.un[jj] <- solve(n*(n-1)*bw.prod)*(sum(np.resid.star*fw*e.store))
			sn <- 2*solve(n*(n-1)*bw.prod)*(sum(np.resid.star^2*fw^2*e2.store))
			boot.tstat.norm[jj] <- n*sqrt(bw.prod)*boot.tstat.un[jj]/sqrt(sn)

		}

		## Calculate p-value
		rank.tstat.un <- rank(c(tstat.un,boot.tstat.un))
		rank.tstat.norm <- rank(c(tstat.norm,boot.tstat.norm))

		## p-values
		p.value.un <- 1-(rank.tstat.un[1]/(nb+1))
		p.value.norm <- 1-(rank.tstat.norm[1]/(nb+1))

		## Listing items to send back
		return.list <- list(tstat.un=tstat.un,tstat.norm=tstat.norm,p.value.un=p.value.un,
						p.value.norm=p.value.norm,boot.tstat.un=boot.tstat.un,
						boot.tstat.norm=boot.tstat.norm,bw.x=bw.x,bw.w=bw.w,nb=nb)

		return(return.list)
 
 	}

	## Test for significance of discrete regressors in presence of mixed data
	## This will only test for presence of single discrete irrelevant variable
	## It is too time consuming to consider several variables in practice
	## Options for LLLS estimation are available in the code and there is no theory restriction as in the previous case
	hrl.test <- function(y,x,w,data.type,np.est=NULL,bw=NULL,nb){

		n <- length(y)
		x <- as.matrix(x)
		q <- ncol(x)
		qc <- length(subset(data.type,data.type==0))
		qc1 <- qc+1
		qc.zero <- c(1,rep(0,qc))
		w <- as.matrix(w)
		unique.w <- as.matrix(unique(w))	
		unique.w <- unique.w[order(unique.w),]
		uw <- length(unique.w)

		epsilon <- 0.00001

		## determine which element of w corresponds to x
		x.element <- rep(0,q)

		for (j in 1:q){

			x.element[j] <- ifelse(all(x[,j]==w),j,0)

		}

		x.element <- sum(x.element)

		data.type.w <- data.type[x.element]

		ones <- rep(1,n)
 
		if(is.null(np.est)==TRUE){
			np.est = "lcls"
		}
 
		## Estimate bandwidths for x if not given
		if(is.null(bw)==TRUE){

			## Rule of Thumb
			bw.start <- rep(0.5,q)

			for (j in 1:q){

				if(data.type[j]==0){

					bw.start[j] <- 1.06*sd(x[,j])*n^(-1/(4+qc.x))

				}

			}

			lower <- rep(0,q)
			upper <- rep(1,q)

			for (j in 1:q){ 
				if(data.type[j]==0){
					upper[j] <- 5*sd(x[,j])
				}
			}

  			if(np.est=="lcls") {
				bw.optim <- bobyqa(bw.start,lcls.lscv.discrete,lower,upper,control = list(npt = 4*n),y=y,x=x,data.type=data.type.x)
			}
  			if(np.est=="llls") {
				bw.optim <- bobyqa(bw.start,llls.lscv.discrete,lower,upper,control = list(npt = 4*n),y=y,x=x,data.type=data.type.x)
			}

			bw <- bw.optim$par

		}

		bw <- bw

		bw.w <- bw[x.element]

		## Estimation of the test statistic
		## Starting with a giant kernel array for counterfactuals
		KK.store.all <- array(0,dim=c(n,n,uw))

		for (j in 1:n){

			KK <- ones

			for (jj in 1:q){
       
				if(data.type[jj]==0){				
					
					dx <- (x[,jj] - x[j,jj])/bw[jj]
					KK <- KK*kk(dx)

				}

				if(data.type[jj]==1){

					dx <- (x[,jj] - x[j,jj])
					KK <- KK*kku(dx,bw[jj])

				}

				if(data.type[jj]==2){

					dx <- (x[,jj] - x[j,jj])
					KK <- KK*kko(dx,bw[jj])	

				}

			}

			for (jj in 1:uw){

				KK.store.all[,j,jj] <- KK

				if(w[j]!=unique.w[jj]){	
		
					if(data.type.w==1){
						KK.store.all[j,j,jj] <- KK[j]*kku((w[j] - unique.w[jj]),bw.w)/kku((w[j] - w[j]),bw.w)

					}

					if(data.type.w==2){
						KK.store.all[j,j,jj] <- KK[j]*kko((w[j] - unique.w[jj]),bw.w)/kko((w[j] - w[j]),bw.w)

					}

				}

			}

		}

  		if(np.est=="lcls"){

			thetahat.all <- matrix(0,n,uw)
			thetahat.sum <- matrix(0,n)

			for (j in 1:n){

				for (jj in 1:uw){

					thetahat.all[j,jj] <- sum(y*KK.store.all[,j,jj])/sum(KK.store.all[,j,jj])

					if(jj!=1){

						thetahat.sum[j] <- thetahat.sum[j] + (thetahat.all[j,jj] - thetahat.all[j,1])^2

					}

				}

			}

			tstat <- sum(thetahat.sum)

  		}

  		if(np.est=="llls"){

			thetahat.all <- matrix(0,n,uw)
			thetahat.sum <- matrix(0,n)

			for (j in 1:n){

				for (jj in 1:uw){

					XX <- ones
	
					for (jjj in 1:q){
       
						if(data.type[jjj]==0){				

							xt <- x[,jjj] - x[j,jjj]
							XX <- cbind(XX,xt)

						}

					}

					XK <- ones*KK.store.all[,j,jj]

					for (jjj in 1:q){

						if(data.type[jjj]==0){	

							XK <-cbind(XK,XX[,jjj+1]*KK.store.all[,j,jj])

						}

					}

					XK <- t(XK)

					## Ridging (if necessary)
					ridge <- 0

					while(tryCatch(as.matrix(solve(XK%*%XX+diag(rep(ridge,qc1)))),
							error = function(e){
							return(matrix(FALSE,qc1,qc1))
							})[1,1]==FALSE) {
						ridge <- ridge + epsilon
					}

					XKX <- XK%*%XX + diag(rep(ridge,qc1))
					XKXI <- solve(XKX)

					XKY <- XK%*%y

					thetahat.all[j,jj] <- qc.zero%*%(XKXI%*%XKY)

					if(jj!=1){

						thetahat.sum[j] <- thetahat.sum[j] + (thetahat.all[j,jj] - thetahat.all[j,1])^2

					}

				}

			}

			tstat <- sum(thetahat.sum)

  		}

		## Bootstrap test statistic
		boot.tstat <- numeric(nb)

		for (jj in 1:nb){

			## Randomly select w
			w.star <- sample(w,n,replace=TRUE)

			temp.KK.store.all <- KK.store.all

			for (j in 1:n){

				## New KK.store.all matrix
				for (jjj in 1:uw){
		
					if(data.type.w==1){
						temp.KK.store.all[j,j,jjj] <- temp.KK.store.all[j,j,jjj]*kku((w.star[j] - unique.w[jjj]),bw.w)/kku((w[j] - unique.w[jjj]),bw.w)

					}

					if(data.type.w==2){
						temp.KK.store.all[j,j,jjj] <- temp.KK.store.all[j,j,jjj]*kko((w.star[j] - unique.w[jjj]),bw.w)/kko((w[j] - unique.w[jjj]),bw.w)

					}

				}

			}

			## Restricted model estimation
  			if(np.est=="lcls"){

				thetahat.all <- matrix(0,n,uw)
				thetahat.sum <- matrix(0,n)

				for (j in 1:n){

					for (jjj in 1:uw){

						thetahat.all[j,jjj] <- sum(y*temp.KK.store.all[,j,jjj])/sum(temp.KK.store.all[,j,jjj])

						if(jjj!=1){

							thetahat.sum[j] <- thetahat.sum[j] + (thetahat.all[j,jjj] - thetahat.all[j,1])^2

						}

					}

				}

				boot.tstat[jj] <- sum(thetahat.sum)

  			}

  			if(np.est=="llls") {
				thetahat.all <- matrix(0,n,uw)
				thetahat.sum <- matrix(0,n)

				temp.x <- x
				temp.x[,x.element] <- replace(temp.x[,x.element], seq(1,n,1), w.star)

				for (j in 1:n){

					for (jjjj in 1:uw){

						XX <- ones
	
						for (jjj in 1:q){
       
							if(data.type[jjj]==0){				

								xt <- temp.x[,jjj] - temp.x[j,jjj]
								XX <- cbind(XX,xt)

							}

						}

						XK <- ones*temp.KK.store.all[,j,jjjj]

						for (jjj in 1:q){

							if(data.type[jjj]==0){	

								XK <-cbind(XK,XX[,jjj+1]*temp.KK.store.all[,j,jjjj])

							}

						}

						XK <- t(XK)

						## Ridging (if necessary)
						ridge <- 0

						while(tryCatch(as.matrix(solve(XK%*%XX+diag(rep(ridge,qc1)))),
								error = function(e){
								return(matrix(FALSE,qc1,qc1))
								})[1,1]==FALSE) {
							ridge <- ridge + epsilon
						}

						XKX <- XK%*%XX + diag(rep(ridge,qc1))
						XKXI <- solve(XKX)

						XKY <- XK%*%y

						thetahat.all[j,jjjj] <- qc.zero%*%(XKXI%*%XKY)

						if(jjjj!=1){

							thetahat.sum[j] <- thetahat.sum[j] + (thetahat.all[j,jjjj] - thetahat.all[j,1])^2

						}

					}

				}

				boot.tstat[jj] <- sum(thetahat.sum)

  			}
  
		}

		## Calculate p-value
		rank.tstat <- rank(c(tstat,boot.tstat))

		## p-values
		p.value <- 1-(rank.tstat[1]/(nb+1))

		## Listing items to send back
		return.list <- list(tstat=tstat,p.value=p.value,boot.tstat=boot.tstat,bw=bw,nb=nb)

		return(return.list)
 
 	}










