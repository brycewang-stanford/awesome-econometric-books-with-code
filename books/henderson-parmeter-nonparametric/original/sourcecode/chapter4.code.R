## All of the procedure code necessary for Chapter 4 - Testing estimated densities 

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
	kdensity <- function(x,bw=NULL,loo=0){

		x <- as.matrix(x)
		q <- ncol(x)
		n <- nrow(x)
		ones <- rep(1,n)
		z <- ncol(x)

		if(is.null(bw)==TRUE){

			## Rule of thumb bandwidth
			bw <- numeric(q)

			for (j in 1:q){

				bw[j] <- 1.06*sd(x[,j])*n^(-1/(4+q))

			}
		}

		## creating product bandwidths
		bw.prod <- 1

		for (j in 1:q){
			bw.prod <- bw.prod*bw[j]
		}

		## Calculate test statistic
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

		## Estimating the density f_w (leave-one-out)
		est.den <- solve((n-1)*bw.prod)*colSums(KK.store)

		## Listing items to send back
		return.list <- list(est.den=est.den,bw=bw,KK.store=KK.store)

		return(return.list)

	}

###############################################################################

## Testing Densities

###############################################################################

	## Equality - Li (1996)
	## y and x must be univariate
	li.test <- function(x,y,bw.x=NULL,bw.y=NULL,nb){

		x <- as.matrix(x)
		y <- as.matrix(y)
		n.x <- nrow(x)
		n.y <- nrow(y)

		if(is.null(bw.x)==TRUE){

			## Rule of thumb bandwidth
			bw.x <- 1.06*apply(x,2,sd)*n.x^(-.2)

		}

		if(is.null(bw.y)==TRUE){

			## Rule of thumb bandwidth
			bw.y <- 1.06*apply(y,2,sd)*n.y^(-.2)

		}

		## Calculating the test statistic
		fx <- kdensity(x,bw=bw.x,loo=1)
		sum.fx <- solve(n.x*(n.x-1)*bw.x)*sum(fx$KK.store)
		sum2.fx <- solve(n.x*(n.x-1)*bw.x)*sum(fx$KK.store^2)

		fy <- kdensity(y,bw=bw.y,loo=1)
		sum.fy <- solve(n.y*(n.y-1)*bw.y)*sum(fy$KK.store)
		sum2.fy <- solve(n.y*(n.y-1)*bw.y)*sum(fy$KK.store^2)

		## Cross-terms
		KK.store.xy <- matrix(0,nrow=n.x,ncol=n.y)

		for (j in 1:n.y){

			dx <- (x - y[j])/bw.y
			KK <- kk(dx)

			KK.store.xy[,j] <- KK
			if (j <= n.x){ KK.store.xy[j,j] <- 0 }
		
		}

		## Estimating the density f_w (leave-one-out)
		sum.fxy <- solve(n.x*(n.y-1)*bw.y)*sum(KK.store.xy)
		sum2.fxy <- solve(n.x*(n.y-1)*bw.y)*sum(KK.store.xy^2)

		KK.store.yx <- matrix(0,nrow=n.y,ncol=n.x)

		for (j in 1:n.x){

			dx <- (y - x[j])/bw.x
			KK <- kk(dx)

			KK.store.yx[,j] <- KK
			if (j <= n.y){ KK.store.yx[j,j] <- 0 }
		
		}

		## Estimating the density f_w (leave-one-out)
		sum.fyx <- solve(n.y*(n.x-1)*bw.x)*sum(KK.store.yx)
		sum2.fyx <- solve(n.y*(n.x-1)*bw.x)*sum(KK.store.yx^2)

		tstat.un <- sum.fx + sum.fy - sum.fxy - sum.fyx
		sn <- (2/sqrt(bw.x*bw.y))*(sum2.fx + sum2.fy + sum2.fxy + sum2.fyx)
		tstat.norm <- sqrt(n.x*n.y*sqrt(bw.x*bw.y))*tstat.un/sqrt(sn)

		## Bootstrap
		boot.tstat.un <- numeric(nb)
		boot.tstat.norm <- numeric(nb)

		for (jj in 1:nb){

			## pool the data and randomly sample with replacement
			pooled.data <- rbind(x,y)
			unif <- ceiling(runif(length(pooled.data),0,length(pooled.data)))
			pooled.data <- pooled.data[unif]
			x.star <- pooled.data[1:n.x]
			y.star <- pooled.data[(n.x+1):(n.x+n.y)]

			## Calculating the test statistic
			fx <- kdensity(x.star,bw=bw.x,loo=1)
			sum.fx <- solve(n.x*(n.x-1)*bw.x)*sum(fx$KK.store)
			sum2.fx <- solve(n.x*(n.x-1)*bw.x)*sum(fx$KK.store^2)

			fy <- kdensity(y.star,bw=bw.y,loo=1)
			sum.fy <- solve(n.y*(n.y-1)*bw.y)*sum(fy$KK.store)
			sum2.fy <- solve(n.y*(n.y-1)*bw.y)*sum(fy$KK.store^2)

			## Cross-terms
			KK.store.xy <- matrix(0,nrow=n.x,ncol=n.y)

			for (j in 1:n.y){

				dx <- (x.star - y.star[j])/bw.y
				KK <- kk(dx)

				KK.store.xy[,j] <- KK
				if (j <= n.x){ KK.store.xy[j,j] <- 0 }
		
			}

			## Estimating the density f_w (leave-one-out)
			sum.fxy <- solve(n.x*(n.y-1)*bw.y)*sum(KK.store.xy)
			sum2.fxy <- solve(n.x*(n.y-1)*bw.y)*sum(KK.store.xy^2)

			KK.store.yx <- matrix(0,nrow=n.y,ncol=n.x)

			for (j in 1:n.x){

				dx <- (y.star - x.star[j])/bw.x
				KK <- kk(dx)

				KK.store.yx[,j] <- KK
				if (j <= n.y){ KK.store.yx[j,j] <- 0 }
		
			}

			## Estimating the density f_w (leave-one-out)
			sum.fyx <- solve(n.y*(n.x-1)*bw.x)*sum(KK.store.yx)
			sum2.fyx <- solve(n.y*(n.x-1)*bw.x)*sum(KK.store.yx^2)

			boot.tstat.un[jj] <- sum.fx + sum.fy - sum.fxy - sum.fyx
			sn <- (2/sqrt(bw.x*bw.y))*(sum2.fx + sum2.fy + sum2.fxy + sum2.fyx)
			boot.tstat.norm[jj] <- sqrt(n.x*n.y*sqrt(bw.x*bw.y))*boot.tstat.un[jj]/sqrt(sn)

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
						boot.tstat.norm=boot.tstat.norm,bw.x=bw.x,bw.y=bw.y,nb=nb)

		return(return.list)
 
 	}

	## Correct parametric form - Fan (1994)
	## x must be univariate
	fan.test <- function(x,bw=NULL,nb){

		x <- as.matrix(x)
		n <- nrow(x)

		if(is.null(bw)==TRUE){

			## Rule of thumb bandwidth
			bw <- 1.06*apply(x,2,sd)*n^(-.2)

		}

		## Calculating the test statistic
		fx <- kdensity(x,bw=bw,loo=1)
		sum.fx <- solve(n*(n-1)*bw)*sum(fx$KK.store)
		sum2.fx <- solve(n*(n-1)*bw)*sum(fx$KK.store^2)

		## Parametric results - Gaussian
		mu.hat <- mean(x)
		sigma.hat <- apply(x,2,sd)
		sigma2.hat <- sigma.hat^2
		
		sum2 <- solve(2*sqrt(pi)*sqrt(bw^2 + sigma2.hat))
		sum3a <- 2*solve(n*sqrt(2*pi)*sqrt(bw^2 + sigma2.hat))
		sum3b <- sum(exp((1/(-2*(bw^2 + sigma2.hat)))*((x-mu.hat)^2)))
		sum3 <- sum3a*sum3b

		tstat.un <- sum.fx + sum2 - sum3
		sn <- 2*sum2.fx
		tstat.norm <- sqrt(n*bw)*tstat.un/sqrt(sn)

		## Bootstrap
		boot.tstat.un <- numeric(nb)
		boot.tstat.norm <- numeric(nb)

		for (jj in 1:nb){

			## randomly sample from normal with mean and variance estimated from the sample
			x.star <- as.matrix(rnorm(n,mean=mu.hat,sd=sigma.hat))

			## Calculating the test statistic
			fx <- kdensity(x.star,bw=bw,loo=1)
			sum.fx <- solve(n*(n-1)*bw)*sum(fx$KK.store)
			sum2.fx <- solve(n*(n-1)*bw)*sum(fx$KK.store^2)
		
			sum3b <- sum(exp((1/(-2*(bw^2 + sigma2.hat)))*((x.star-mu.hat)^2)))
			sum3 <- sum3a*sum3b

			boot.tstat.un[jj] <- sum.fx + sum2 - sum3
			sn <- 2*sum2.fx
			boot.tstat.norm[jj] <- sqrt(n*bw)*boot.tstat.un[jj]/sqrt(sn)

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
						boot.tstat.norm=boot.tstat.norm,bw=bw,nb=nb,
						mu.hat=mu.hat,sigma.hat=sigma.hat)

		return(return.list)
 
 	}

	## Independence - Li (1996)
	## y and x must be univariate
	ind.test <- function(x,y,bw.x=NULL,bw.y=NULL,nb){

		x <- as.matrix(x)
		y <- as.matrix(y)
		n.x <- nrow(x)
		n.y <- nrow(y)

		if(n.x!=n.y){stop("vectors not of same length")}

		n <- n.x
		n2 <- n^2
		n12 <- (n-1)^2

		if(is.null(bw.x)==TRUE){

			## Rule of thumb bandwidth
			bw.x <- 1.06*apply(x,2,sd)*n^(-.2)

		}

		if(is.null(bw.y)==TRUE){

			## Rule of thumb bandwidth
			bw.y <- 1.06*apply(y,2,sd)*n^(-.2)

		}

		## Calculating the test statistic
		fx <- kdensity(x,bw=bw.x,loo=1)
		fy <- kdensity(y,bw=bw.y,loo=1)

		sum1 <- solve(n*(n-1)*bw.x*bw.y)*sum(fx$KK.store*fy$KK.store)
		sum2 <- solve(n2*n12*bw.x*bw.y)*(sum(fx$KK.store)*sum(fy$KK.store))
		sum3 <- (2/n)*sum(fx$est.den*fy$est.den)

		tstat.un <- sum1 + sum2 - sum3
		sn <- 2*solve(n*(n-1)*bw.x*bw.y)*sum(((fx$KK.store)^2)*((fy$KK.store)^2))
		tstat.norm <- n*sqrt(bw.x*bw.y)*tstat.un/sqrt(sn)

		## Bootstrap
		boot.tstat.un <- numeric(nb)
		boot.tstat.norm <- numeric(nb)

		for (jj in 1:nb){

			## randomly sample from each with replacement (separately)
			unif.x <- ceiling(runif(n,0,n))
			unif.y <- ceiling(runif(n,0,n))
			x.star <- x[unif.x]
			y.star <- y[unif.y]

			## Calculating the test statistic
			fx <- kdensity(x.star,bw=bw.x,loo=1)
			fy <- kdensity(y.star,bw=bw.y,loo=1)

			sum1 <- solve(n*(n-1)*bw.x*bw.y)*sum(fx$KK.store*fy$KK.store)
			sum2 <- solve(n2*n12*bw.x*bw.y)*(sum(fx$KK.store)*sum(fy$KK.store))
			sum3 <- (2/n)*sum(fx$est.den*fy$est.den)

			boot.tstat.un[jj] <- sum1 + sum2 - sum3
			sn <- 2*solve(n*(n-1)*bw.x*bw.y)*sum(((fx$KK.store)^2)*((fy$KK.store)^2))
			boot.tstat.norm[jj] <- n*sqrt(bw.x*bw.y)*boot.tstat.un[jj]/sqrt(sn)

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
						boot.tstat.norm=boot.tstat.norm,bw.x=bw.x,bw.y=bw.y,nb=nb)

		return(return.list)
 
 	}

	## Symmetry - Ahmad and Li (1997)
	## x must be univariate
	symmetry.test <- function(x,bw=NULL,nb){

		x <- as.matrix(x)
		n <- nrow(x)

		if(is.null(bw)==TRUE){

			## Rule of thumb bandwidth
			bw <- 1.06*apply(x,2,sd)*n^(-.2)

		}

		## Calculating the test statistic
		fx <- kdensity(x,bw=bw,loo=1)

		## Symmetry kernel store matrix
		KK.store.minus <- matrix(0,nrow=n,ncol=n)

		## n by n kernel matrix can be used later
		for (j in 1:n){
       
			dx <- (x + x[j])/bw
			KK <- kk(dx)

			KK.store.minus[,j] <- KK
			KK.store.minus[j,j] <- 0 	## loo
		
		}

		tstat.un <- solve(n*(n-1)*bw)*sum(fx$KK.store - KK.store.minus)
		sn <- 2*solve(n*(n-1)*bw)*sum((fx$KK.store)^2 + (KK.store.minus)^2 - 2*fx$KK.store*KK.store.minus)
		tstat.norm <- n*sqrt(bw)*tstat.un/sqrt(sn)

		## Bootstrap
		boot.tstat.un <- numeric(nb)
		boot.tstat.norm <- numeric(nb)

		for (jj in 1:nb){

			## randomly sample from normal with mean and variance estimated from the sample
			pooled.data <- matrix(c(x,-x))
			unif <- ceiling(runif(length(pooled.data),0,length(pooled.data)))
			pooled.data <- pooled.data[unif]
			x.star <- pooled.data[1:n]

			## Calculating the test statistic
			fx <- kdensity(x.star,bw=bw,loo=1)

			## Symmetry kernel store matrix
			KK.store.minus <- matrix(0,nrow=n,ncol=n)

			## n by n kernel matrix can be used later
			for (j in 1:n){
       
				dx <- (x.star + x.star[j])/bw
				KK <- kk(dx)

				KK.store.minus[,j] <- KK
				KK.store.minus[j,j] <- 0 	## loo
		
			}

			boot.tstat.un[jj] <- solve(n*(n-1)*bw)*sum(fx$KK.store - KK.store.minus)
			sn <- 2*solve(n*(n-1)*bw)*sum((fx$KK.store)^2 + (KK.store.minus)^2 - 2*fx$KK.store*KK.store.minus)
			boot.tstat.norm[jj] <- n*sqrt(bw)*boot.tstat.un[jj]/sqrt(sn)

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



