## All of the procedure code necessary for Chapter 7 - Densities with discrete data 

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

	## Unordered
	kku <- function(g,lam) ifelse(g==0,1,lam)

	## Ordered
	kko <- function(g,lam) ifelse(g==0,1,lam^abs(g)) 

###############################################################################

## Density estimation for the mixed data case

###############################################################################

	## Multivariate density Estimation
	## Leave-one-out (loo=0) is turned off
	kdensity <- function(x,data.type=NULL,bw=NULL,loo=0){

		x <- as.matrix(x)
		q <- ncol(x)
		n <- nrow(x)
		ones <- rep(1,n)

		if(is.null(data.type)==TRUE){
			data.type <- as.matrix(rep(1,q))
		}

		if(is.null(bw)==TRUE){

			## Rule of thumb bandwidth
			bw <- rep(0.5,q)

			for (j in 1:q){

				if(data.type[j]==0){

					bw[j] <- 1.06*sd(x[,j])*n^(-1/(4+q))

				}

			}

		}

		## creating product bandwidths for cont variables
		bw.prod <- 1

		for (j in 1:q){

			if(data.type[j]==0){

				bw.prod <- bw.prod*bw[j]

			}
		}

		## Calculate test statistic
		## Creating and storing the kernel matricies
		KK.store <- matrix(0,nrow=n,ncol=n)

		## n by n kernel matrix can be used later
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
			if (loo==1){ KK.store[j,j] <- 0 }
		
		}

		## Estimating the density f
		est.den <- solve((n-1)*bw.prod)*colSums(KK.store)

		## Listing items to send back
		return.list <- list(est.den=est.den,bw=bw,KK.store=KK.store)

		return(return.list)

	}


