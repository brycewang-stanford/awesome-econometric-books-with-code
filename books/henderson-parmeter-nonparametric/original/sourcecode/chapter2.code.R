## All of the procedure code necessary for Chapter 2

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

###############################################################################

## Density estimation

###############################################################################

	## Multivariate density Estimation
	## Leave-one-out (loo=0) is turned off
	kdensity <- function(x,bw=NULL,loo=0,kernel="gaussian"){

		x <- as.matrix(x)
		q <- ncol(x)
		n <- nrow(x)
		ones <- rep(1,n)
    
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

		if(is.null(bw)==TRUE){
      
		  if(kernel=="epanechnikov") {
		    bw <- 2.345*apply(x,2,sd)*n^(-1/(4+q))
		  }
		  if(kernel=="biweight") {
		    bw <- 2.778*apply(x,2,sd)*n^(-1/(4+q))
		  }
		  if(kernel=="triweight") {
		    bw <- 3.154*apply(x,2,sd)*n^(-1/(4+q))
		  }
		  if(kernel=="gaussian") {
		    bw <- 1.059*apply(x,2,sd)*n^(-1/(4+q))
		  }	

		}

		## creating product bandwidths for cont variables (joint dist only)
		bw.prod <- 1

		for (j in 1:q){

				bw.prod <- bw.prod*bw[j]

		}

		## Creating and storing the kernel matricies
		KK.store <- matrix(0,nrow=n,ncol=n)

		## n by n kernel matrix can be used later
		for (j in 1:n){

			KK <- ones

			for (jj in 1:q){

					
					dx <- (x[,jj] - x[j,jj])/bw[jj]
					KK <- KK*kk(dx)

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

###############################################################################

## Bandwidth selection for the density estimates

###############################################################################

  ## lscv for joint densities
  lscv <- function(bw,x,kernel="gaussian"){
    
    x <- as.matrix(x)
    q <- ncol(x)
    n <- nrow(x)
    ones <- as.matrix(rep(1,n))
    
    bw.prod <- 1
    
    for (j in 1:q){
      
      bw.prod <- bw.prod*bw[j]
      
    }
    
    ## basic and convolution kernels
    if(kernel=="epanechnikov") {
      kk <- function(g) ifelse(abs(g)<=1, 0.75*(1-g^2), 0)
      kk1 <- function(g) ifelse(abs(g)<=2,(3/160)*((2-abs(g))^3)*((g^2)+6*abs(g)+4), 0)
    }
    if(kernel=="biweight") {
      kk <- function(g) ifelse(abs(g)<=1, (15/16)*(1-g^2)^2, 0)
      kk1 <- function(g) ifelse(abs(g)<=2, (5/3584)*((2-abs(g))^5)*((g^4)+(10*abs(g)^3)+36*(g^2)+40*abs(g)+16), 0)
    }
    if(kernel=="triweight") {
      kk <- function(g) ifelse(abs(g)<=1, (35/32)*(1-g^2)^3, 0)
      kk1 <- function(g) ifelse(abs(g)<=2, (35/1757184)*((2-abs(g))^7)*(5*(g^6)+70*(abs(g)^5) + 404*(g^4)+1176*(abs(g)^3)+1616*(g^2)+1120*abs(g)+320),0)
    }
    if(kernel=="gaussian") {
      kk <- function(g) (1/sqrt(2*pi))*exp(-0.5*g^2)
      kk1 <- function(g) (1/sqrt(4*pi))*exp(-0.25*g^2)
    }
    
    if(min(bw)<=0){
      
      return(.Machine$double.xmax)
      
    } else {
          
      ## Creating and storing the kernel matricies
      KK.store <- matrix(0,nrow=n,ncol=n)
      KK1.store <- matrix(0,nrow=n,ncol=n)
      
      ## n by n kernel matrix can be used later
      for (j in 1:n){
        
        KK <- ones
        KK1 <- ones
        
        for (jj in 1:q){
          
          
          dx <- (x[,jj] - x[j,jj])/bw[jj]
          KK <- KK*kk(dx)
          KK1 <- KK1*kk1(dx)
          
        }
        
        KK.store[,j] <- KK
        KK.store[j,j] <- 0    ## loo for standard kernel only
        KK1.store[,j] <- KK1
        
      }
      
      lscv.evaluation <- solve((n^2)*bw.prod)*sum(colSums(KK1.store)) - 2*solve(n*(n-1)*bw.prod)*sum(colSums(KK.store))
    
      return(sum(lscv.evaluation))
    
    }
    
  }

  ## lcv for joint densities
  ## will need to define kernel prior to this unless I can figure something else out
	lcv <- function(bw,x,kernel="gaussian"){

		x <- as.matrix(x)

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
    
		if(min(bw)<=0){

			return(.Machine$double.xmax)

		} else {

  			if(kernel=="epanechnikov") {
    				fhat <- kdensity(x=x,bw=bw,loo=1,kernel="epanechnikov")
  			}
  			if(kernel=="biweight") {
    				fhat <- kdensity(x=x,bw=bw,loo=1,kernel="biweight")
  			}
	  		if(kernel=="triweight") {
    				fhat <- kdensity(x=x,bw=bw,loo=1,kernel="triweight")
  			}
  			if(kernel=="gaussian") {
    				fhat <- kdensity(x=x,bw=bw,loo=1,kernel="gaussian")
  			}

			fhat <- fhat$est.den
			fhat <- log(fhat)

			## minus as we use a min procedure 
			return(mean(-fhat))

		}

	}

  ## direct plug-in approach (univariate, one-step with gaussian kernel only)
  dpi <- function(x){
    
    x <- as.vector(x)
    x.sd <- sd(x)
    n <- length(x)
    
    #h1 <- 0.75621*x.sd*n^(-1/7)
    
    ## kernel derivatives
    kk.six <- function(g) (g^6 - 15*g^4 + 45*g^2 - 15)*(1/sqrt(2*pi))*exp(-0.5*g^2)
    kk.four <- function(g) (g^4 - 6*g^2 + 3)*(1/sqrt(2*pi))*exp(-0.5*g^2)
    kk.two <- function(g) (g^2 - 1)*(1/sqrt(2*pi))*exp(-0.5*g^2)

    rf6 <- solve(16*(x.sd^7)*sqrt(pi))*(-15)
    h.carrot <- ((-2)*(3/sqrt(2*pi))*solve(1*rf6*n))^(1/7)
    
    ## Creating and storing the kernel matricies
    KK.store <- matrix(0,nrow=n,ncol=n)
    
    ## n by n kernel matrix can be used later
    for (j in 1:n){
      
      dx <- (x - x[j])/h.carrot 
      KK.store[,j] <- kk.four(dx)
      
    }
    
    ## check this one again too
    rf2 <- solve(n*n*(h.carrot^(-3)))*sum(colSums(KK.store))
    
    ## this part below is incorrect
    h.dpi <- ((1/sqrt(2*pi))*solve(1*rf2*n))^(1/5)
      
    return(h.dpi)
    
  }
	
