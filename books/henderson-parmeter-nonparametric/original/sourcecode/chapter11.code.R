## All of the procedure code necessary for Chapter 11 - Panel Data 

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
## Pooled Regression (LCLS, LLLS)
###############################################################################

	## LCLS (loo = 0 -> leave-one-out estimator)
	## loo = 0 by default and you only need to specify if you want a loo
	lcls.pooled <- function(y,x,h,n.ind,t.ind,loo=0){

		firm <- unique(n.ind)
		n.firm <- length(firm)
		t.firm <- sapply(1:n.firm,function(i){length(which(n.ind==firm[i]))})
		nt <- length(y)
		q <- ncol(x)
		q1 <- q+1
		ones <- rep(1,nt)
		epsilon <- 0.00001

		thetahat <- matrix(0,ncol=q1,nrow=nt)

		for(j in 1:n.firm){ 

 			xl <- sum(t.firm[1:j]) - t.firm[j] + 1
			xu <- sum(t.firm[1:j])

 			if (loo==1){

				KK <- rep(1,nt-t.firm[j])

				for (jj in 1:t.firm[j]){

					for (jjj in 1:q){
       
						dx <- (x[-(xl:xu),jjj] - x[(xl+jj-1),jjj])/h[jjj]
						KK <- KK*kk(dx)

					}

					if (sum(KK) < epsilon) { KK <- KK + epsilon }

					thetahat[(xl+jj-1),1] <- sum(y[-(xl:xu)]*KK)/sum(KK)

				}


 			} else {

				KK <- ones

				for (jj in 1:t.firm[j]){

					for (jjj in 1:q){
       
						dx <- (x[,jjj] - x[(xl+jj-1),jjj])/h[jjj]
						KK <- KK*kk(dx)

					}

					if (sum(KK) < epsilon) { KK <- KK + epsilon }

					thetahat[(xl+jj-1),1] <- sum(y*KK)/sum(KK)

					dkdx <- matrix(0,ncol=q,nrow=nt)

					for (jjj in 1:q){
       
						dx2 <- (x[,jjj] - x[(xl+jj-1),jjj])/(h[jjj]^2)
						dkdx[,jjj] <- KK*dx2

					}

					for (jjj in 1:q){

						thetahat[(xl+jj-1),jjj+1] <- ((sum(y*dkdx[,jjj])*sum(KK)) - (sum(y*KK)*sum(dkdx[,jjj])))/((sum(KK))^2)

					}

				}

			}

		}

		## Listing items to send back
		return.list <- list(mhat=thetahat[,1],betahat=thetahat[,2:q1])

		return(return.list)

	}


	## LLLS (loo = 0 -> leave-one-out estimator)
	## loo = 0 by default and you only need to specify if you want a loo
	llls.pooled <- function(y,x,h,n.ind,t.ind,loo=0){

		firm <- unique(n.ind)
		n.firm <- length(firm)
		t.firm <- sapply(1:n.firm,function(i){length(which(n.ind==firm[i]))})
		nt <- length(y)
		q <- ncol(x)
		q1 <- q+1
		ones <- rep(1,nt)
		epsilon <- 0.00001

		thetahat <- matrix(0,ncol=q1,nrow=0)

		for(j in 1:n.firm){ 

 			xl <- sum(t.firm[1:j]) - t.firm[j] + 1
			xu <- sum(t.firm[1:j])

 			if (loo==1){

				for (jj in 1:t.firm[j]){

					XX <- rep(1,nt-t.firm[j])
					KK <- rep(1,nt-t.firm[j])

					for (jjj in 1:q){
       
						dx <- (x[-(xl:xu),jjj] - x[(xl+jj-1),jjj])/h[jjj]
						KK <- KK*kk(dx)

						xt <- (x[-(xl:xu),jjj] - x[(xl+jj-1),jjj])
						XX <- cbind(XX,xt)

					}

					XK <- rep(1,nt-t.firm[j])*KK

					for (jjj in 1:q){

						XK <-cbind(XK,XX[,jjj+1]*KK)

					}

					XK <- t(XK)

					## Ridging (if necessary)
					ridge <- 0

					while(tryCatch(as.matrix(solve(XK%*%XX+diag(rep(ridge,q1)))),
						error = function(e){
						return(matrix(FALSE,q1,q1))
						})[1,1]==FALSE) {
					ridge <- ridge + epsilon
					}

					XKX <- XK%*%XX + diag(rep(ridge,q1))
					XKXI <- solve(XKX)

					XKY <- XK%*%y[-(xl:xu)]

 	      			thetahat.estimate <- XKXI%*%XKY	
					thetahat.estimate <- t(thetahat.estimate)
					thetahat <- rbind(thetahat,thetahat.estimate)

				}

 			} else {

				for (jj in 1:t.firm[j]){

					XX <- ones
					KK <- ones

					for (jjj in 1:q){
       
						dx <- (x[,jjj] - x[(xl+jj-1),jjj])/h[jjj]
						KK <- KK*kk(dx)

						xt <- (x[,jjj] - x[(xl+jj-1),jjj])
						XX <- cbind(XX,xt)

					}

					XK <- ones*KK

					for (jjj in 1:q){

						XK <-cbind(XK,XX[,jjj+1]*KK)

					}

					XK <- t(XK)

					## Ridging (if necessary)
					ridge <- 0

					while(tryCatch(as.matrix(solve(XK%*%XX+diag(rep(ridge,q1)))),
						error = function(e){
						return(matrix(FALSE,q1,q1))
						})[1,1]==FALSE) {
						ridge <- ridge + epsilon
					}

					XKX <- XK%*%XX + diag(rep(ridge,q1))
					XKXI <- solve(XKX)

					XKY <- XK%*%y

 	      			thetahat.estimate <- XKXI%*%XKY	
					thetahat.estimate <- t(thetahat.estimate)
					thetahat <- rbind(thetahat,thetahat.estimate)

				}

			}

		}

		## Listing items to send back
		return.list <- list(mhat=thetahat[,1],betahat=thetahat[,2:q1])

		return(return.list)
	}

###############################################################################

## Random Effects (LLWLS, Wang(2003))

###############################################################################

	## LLWLS (loo = 0 -> leave-one-firm-out estimator)
	## loo = 0 by default and you only need to specify if you want a loo
	llwls <- function(y,x,h,n.ind,t.ind,sig1.sq,sigv.sq,loo=0){

		## Calculating omega
		## Check first if the data are balanced
		nt <- length(y)
		q <- ncol(x)
		q1 <- q+1
		ones <- rep(1,nt)
		epsilon <- 0.00001

		firm <- unique(n.ind)
		n.firm <- length(firm)
		t.firm <- sapply(1:n.firm,function(i){length(which(n.ind==firm[i]))})

		if(length(unique(t.firm))==1){

			n <- n.firm
			t <- t.firm[1]

			## Baltagi matricies
			pee <- kronecker(diag(1,n),matrix(1/t,nrow=t,ncol=t))
			que <- kronecker(diag(1,n),(diag(1,t)-matrix(1/t,nrow=t,ncol=t)))

		} else {

			## Baltagi matricies
			pee <- matrix(0,nrow=nt,ncol=nt)
			que <- matrix(0,nrow=nt,ncol=nt)
		
			for (jj in 1:n.firm){

 				xl <- sum(t.firm[1:jj]) - t.firm[jj] + 1
				xu <- sum(t.firm[1:jj])

				pee[(xl:xu),(xl:xu)] <- matrix(1/t.firm[jj],nrow=t.firm[jj],ncol=t.firm[jj])
				que[(xl:xu),(xl:xu)] <- diag(1,t.firm[jj])-matrix(1/t.firm[jj],nrow=t.firm[jj],ncol=t.firm[jj])

			}

		}

		omega.inv <- pee/as.vector(sig1.sq) + que/as.vector(sigv.sq)

		thetahat <- matrix(0,ncol=q1,nrow=0)

		for(j in 1:n.firm){ 

 			xl <- sum(t.firm[1:j]) - t.firm[j] + 1
			xu <- sum(t.firm[1:j])

 			if (loo==1){

				for (jj in 1:t.firm[j]){

					omega.inv.loo <- omega.inv[-(xl:xu),-(xl:xu)]

					XX <- rep(1,nt-t.firm[j])
					KK <- rep(1,nt-t.firm[j])

					for (jjj in 1:q){
       
						dx <- (x[-(xl:xu),jjj] - x[(xl+jj-1),jjj])/h[jjj]
						KK <- KK*kk(dx)

						xt <- (x[-(xl:xu),jjj] - x[(xl+jj-1),jjj])
						XX <- cbind(XX,xt)

					}

					KK <- KK^(1/2)

					XK <- rep(1,nt-t.firm[j])*KK

					for (jjj in 1:q){

						XK <-cbind(XK,XX[,jjj+1]*KK)

					}

					## Ridging (if necessary)
					ridge <- 0

					while(tryCatch(as.matrix(solve(t(XK)%*%omega.inv.loo%*%XK+diag(rep(ridge,q1)))),
						error = function(e){
						return(matrix(FALSE,q1,q1))
						})[1,1]==FALSE) {
					ridge <- ridge + epsilon
					}

					XKX <- t(XK)%*%omega.inv.loo%*%XK + diag(rep(ridge,q1))
					XKXI <- solve(XKX)
					YK <- KK*y[-(xl:xu)]

					XKY <- t(XK)%*%omega.inv.loo%*%YK

 	      			thetahat.estimate <- XKXI%*%XKY	
					thetahat.estimate <- t(thetahat.estimate)
					thetahat <- rbind(thetahat,thetahat.estimate)

				}

 			} else {

				for (jj in 1:t.firm[j]){

					XX <- ones
					KK <- ones

					for (jjj in 1:q){
       
						dx <- (x[,jjj] - x[(xl+jj-1),jjj])/h[jjj]
						KK <- KK*kk(dx)

						xt <- (x[,jjj] - x[(xl+jj-1),jjj])
						XX <- cbind(XX,xt)

					}

					KK <- KK^(1/2)
					XK <- ones*KK

					for (jjj in 1:q){

						XK <-cbind(XK,XX[,jjj+1]*KK)

					}

					## Ridging (if necessary)
					ridge <- 0

					while(tryCatch(as.matrix(solve(t(XK)%*%omega.inv%*%XK+diag(rep(ridge,q1)))),
						error = function(e){
						return(matrix(FALSE,q1,q1))
						})[1,1]==FALSE) {
					ridge <- ridge + epsilon
					}

					XKX <- t(XK)%*%omega.inv%*%XK + diag(rep(ridge,q1))
					XKXI <- solve(XKX)
					YK <- KK*y

					XKY <- t(XK)%*%omega.inv%*%YK

 	      			thetahat.estimate <- XKXI%*%XKY	
					thetahat.estimate <- t(thetahat.estimate)
					thetahat <- rbind(thetahat,thetahat.estimate)

				}

			}

		}

		## Listing items to send back
		return.list <- list(mhat=thetahat[,1],betahat=thetahat[,2:q1])

		return(return.list)
	}

	## Wang (loo = 0 -> leave-one-firm-out estimator)
	## loo = 0 by default and you only need to specify if you want a loo
	wang <- function(y,x,h,m.initial,n.ind,t.ind,sig1.sq,sigv.sq,loo=0){

		firm <- unique(n.ind)
		n.firm <- length(firm)
		t.firm <- sapply(1:n.firm,function(i){length(which(n.ind==firm[i]))})
		nt <- length(y)
		q <- ncol(x)
		q1 <- q+1
		ones <- rep(1,nt)
		epsilon <- 0.00001

		## Baltagi matricies
		pee <- matrix(0,nrow=nt,ncol=nt)
		que <- matrix(0,nrow=nt,ncol=nt)
		
		for (jj in 1:n.firm){

 			xl <- sum(t.firm[1:jj]) - t.firm[jj] + 1
			xu <- sum(t.firm[1:jj])

			pee[(xl:xu),(xl:xu)] <- matrix(1/t.firm[jj],nrow=t.firm[jj],ncol=t.firm[jj])
			que[(xl:xu),(xl:xu)] <- diag(1,t.firm[jj])-matrix(1/t.firm[jj],nrow=t.firm[jj],ncol=t.firm[jj])

		}

		omega.inv <- as.vector(1/sig1.sq)*pee + as.vector(1/sigv.sq)*que

		sts <- numeric(nt)
		sttc <- numeric(nt)
		stsc <- numeric(nt)

		for (jj in 1:n.firm){

 			xl <- sum(t.firm[1:jj]) - t.firm[jj] + 1
			xu <- sum(t.firm[1:jj])

			sts[xl] <- omega.inv[xl,xl]
			sts[(xl+1):xu] <- rep(-omega.inv[(xl+1),xu],(t.firm[jj]-1))
			sttc[xl:xu] <- rep(omega.inv[xl,xl],t.firm[jj])
			stsc[xl:xu] <- rep(-omega.inv[(xl+1),xl],t.firm[jj])

		}

		## Start iteration here
		m.resid = y - m.initial
		resid.sum <- numeric(nt)

		for (j in 1:n.firm){

 			xl <- sum(t.firm[1:j]) - t.firm[j] + 1
			xu <- sum(t.firm[1:j])

			resid.sum[xl:xu] <- sum(m.resid[xl:xu])

		}

		thetahat <- matrix(0,ncol=q1,nrow=0)

		for(j in 1:n.firm){ 

 			xl <- sum(t.firm[1:j]) - t.firm[j] + 1
			xu <- sum(t.firm[1:j])

 			if (loo==1){

				for (jj in 1:t.firm[j]){

					XX <- rep(1,nt-t.firm[j])
					KK <- rep(1,nt-t.firm[j])

					for (jjj in 1:q){
       
						dx <- (x[-(xl:xu),jjj] - x[(xl+jj-1),jjj])/h[jjj]
						KK <- KK*kk(dx)

						xt <- (x[-(xl:xu),jjj] - x[(xl+jj-1),jjj])
						XX <- cbind(XX,xt)

					}

					KK <- KK*sts[-(xl:xu)]

					XK <- rep(1,nt-t.firm[j])*KK

					for (jjj in 1:q){

						XK <-cbind(XK,XX[,jjj+1]*KK)

					}

					XK <- t(XK)

					## Ridging (if necessary)
					ridge <- 0

					while(tryCatch(as.matrix(solve(XK%*%XX+diag(rep(ridge,q1)))),
						error = function(e){
						return(matrix(FALSE,q1,q1))
						})[1,1]==FALSE) {
					ridge <- ridge + epsilon
					}

					XKX <- XK%*%XX + diag(rep(ridge,q1))
					XKXI <- solve(XKX)

					ystar <- sttc[-(xl:xu)]*y[-(xl:xu)] - stsc[-(xl:xu)]*resid.sum[-(xl:xu)] - stsc[-(xl:xu)]*m.resid[-(xl:xu)]

					XKY <- XK%*%ystar

 	      			thetahat.estimate <- XKXI%*%XKY	
					thetahat.estimate <- t(thetahat.estimate)
					thetahat <- rbind(thetahat,thetahat.estimate)

				}

 			} else {

				for (jj in 1:t.firm[j]){

					XX <- ones
					KK <- ones

					for (jjj in 1:q){
       
						dx <- (x[,jjj] - x[(xl+jj-1),jjj])/h[jjj]
						KK <- KK*kk(dx)

						xt <- (x[,jjj] - x[(xl+jj-1),jjj])
						XX <- cbind(XX,xt)

					}

					KK <- KK*sts

					XK <- ones*KK

					for (jjj in 1:q){

						XK <-cbind(XK,XX[,jjj+1]*KK)

					}

					XK <- t(XK)

					## Ridging (if necessary)
					ridge <- 0

					while(tryCatch(as.matrix(solve(XK%*%XX+diag(rep(ridge,q1)))),
						error = function(e){
						return(matrix(FALSE,q1,q1))
						})[1,1]==FALSE) {
						ridge <- ridge + epsilon
					}

					XKX <- XK%*%XX + diag(rep(ridge,q1))
					XKXI <- solve(XKX)

					ystar <- sttc*y - stsc*resid.sum - stsc*m.resid

					XKY <- XK%*%ystar

 	      			thetahat.estimate <- XKXI%*%XKY	
					thetahat.estimate <- t(thetahat.estimate)
					thetahat <- rbind(thetahat,thetahat.estimate)

				}

			}

		}

		## Listing items to send back
		return.list <- list(mhat=thetahat[,1],betahat=thetahat[,2:q1])

		return(return.list)
	}

###############################################################################

## Fixed Effects (NPFE, Henderson, Carroll and Li)

###############################################################################

	## NPFE (loo = 0 -> leave-one-firm-out estimator)
	## loo = 0 by default and you only need to specify if you want a loo
	npfe <- function(h,y,x,m.initial,n.ind,t.ind,sigv.sq,loo=0){

		x <- as.matrix(x)
		y <- as.matrix(y)
		firm <- unique(n.ind)
		n.firm <- length(firm)
		t.firm <- sapply(1:n.firm,function(i){length(which(n.ind==firm[i]))})
		nt <- length(y)
		q <- ncol(x)
		q1 <- q+1
		ones <- rep(1,nt)
		epsilon <- 0.00001

		## Start iteration here
		vh <- matrix(0,nrow=nt,ncol=1)

		for (j in 1:n.firm){

 			xl <- sum(t.firm[1:j]) - t.firm[j] + 1
			xu <- sum(t.firm[1:j])

			hil<- (y[(xl+1):xu] - m.initial[(xl+1):xu]) - (y[xl] - m.initial[xl])

			i.t1 <- diag(1,t.firm[j]-1)
			e.t1 <- rep(1,t.firm[j]-1)
			v.matrix <- as.vector(sigv.sq)*(i.t1 + (e.t1%*%t(e.t1)))
			v.inv <- solve(v.matrix)

			vh[(xl+1):xu] <- v.inv%*%hil

		}

		thetahat <- matrix(0,ncol=q1,nrow=0)

		for(j in 1:n.firm){ 

 			xl <- sum(t.firm[1:j]) - t.firm[j] + 1
			xu <- sum(t.firm[1:j])

 			if (loo==1){

				for (jj in 1:t.firm[j]){

					XX <- rep(1,nt-t.firm[j])
					KK <- rep(1,nt-t.firm[j])

					for (jjj in 1:q){
       
						dx <- (x[-(xl:xu),jjj] - x[(xl+jj-1),jjj])/h[jjj]
						KK <- KK*kk(dx)
						XX <- cbind(XX,dx)

					}

					XK <- rep(1,nt-t.firm[j])*KK

					for (jjj in 1:q){

						XK <-cbind(XK,XX[,jjj+1]*KK)

					}

					d3.temp <- matrix(0,nrow=0,ncol=q1)
					t.firm.temp <- t.firm[-j]

					for (jjjj in 1:length(t.firm.temp)){

 						xl.t <- sum(t.firm.temp[1:jjjj]) - t.firm.temp[jjjj] + 1
						xu.t <- sum(t.firm.temp[1:jjjj])
						
						d3.temp.temp <- rowSums(t(XK[((xl.t+1):xu.t),])*(vh[(xl.t+1):xu.t])) - XK[xl.t]%*%vh[xl.t+1]
						d3.temp <- rbind(d3.temp,d3.temp.temp)

					}

					XK <- t(XK)

					pt <- (t.firm[j]-1)/(t.firm[j]*as.vector(sigv.sq))

					## Ridging (if necessary)
					ridge <- 0

					while(tryCatch(as.matrix(solve(as.vector(pt)*XK%*%XX+diag(rep(ridge,q1)))),
						error = function(e){
						return(matrix(FALSE,q1,q1))
						})[1,1]==FALSE) {
						ridge <- ridge + epsilon
					}

					XKX <- as.vector(pt)*XK%*%XX + diag(rep(ridge,q1))

					d1 <- solve(XKX)
					d2 <- pt*XK%*%m.initial[-(xl:xu)]

					d3 <- colSums(d3.temp)

 	      			thetahat.estimate <- d1%*%(d2+d3)		
					thetahat.estimate <- t(thetahat.estimate)
					thetahat <- rbind(thetahat,thetahat.estimate)

				}

 			} else {

				for (jj in 1:t.firm[j]){

					XX <- ones
					KK <- ones

					for (jjj in 1:q){
       
						dx <- (x[,jjj] - x[(xl+jj-1),jjj])/h[jjj]
						KK <- KK*kk(dx)
						XX <- cbind(XX,dx)

					}

					XK <- ones*KK

					for (jjj in 1:q){

						XK <-cbind(XK,XX[,jjj+1]*KK)

					}

					d3.temp<-matrix(0,nrow=n.firm,ncol=q1)

					for (jjjj in 1:n.firm){

 						xl.t <- sum(t.firm[1:jjjj]) - t.firm[jjjj] + 1
						xu.t <- sum(t.firm[1:jjjj])

						d3.temp[jjjj,] <- rowSums(t(XK[((xl.t+1):xu.t),])*(vh[(xl.t+1):xu.t])) - XK[xl.t]%*%vh[xl.t+1]

					}

					XK <- t(XK)

					pt <- (t.firm[j]-1)/(t.firm[j]*as.vector(sigv.sq))

					## Ridging (if necessary)
					ridge <- 0

					while(tryCatch(as.matrix(solve(as.vector(pt)*XK%*%XX+diag(rep(ridge,q1)))),
						error = function(e){
						return(matrix(FALSE,q1,q1))
						})[1,1]==FALSE) {
						ridge <- ridge + epsilon
					}

					XKX <- as.vector(pt)*XK%*%XX + diag(rep(ridge,q1))

					d1 <- solve(XKX)
					d2 <- pt*XK%*%m.initial

					d3 <- colSums(d3.temp)

 	      			thetahat.estimate <- d1%*%(d2+d3)	
					thetahat.estimate <- t(thetahat.estimate)
					thetahat <- rbind(thetahat,thetahat.estimate)

				}

			}

		}

		## this is the step that is missing from HCL
		betahat <- matrix(0,nrow=nt,ncol=q)

		for (j in 1:q){

			betahat[,j] <- thetahat[,j+1]/h[j]

		}

		return.list <- list(mhat=thetahat[,1],betahat=betahat)
		return(return.list)


	}
	
###############################################################################

## Li and Racine LLLS

###############################################################################


	## Li and Racine LLLS (loo = 0 -> leave-one-firm-out estimator)
	## loo = 0 by default and you only need to specify if you want a loo
	llls.panel.discrete <- function(y,x,h,data.type,n.ind,t.ind,loo=0){

		## Construct Firm and  Time Indices
		x <- as.matrix(x)
		y <- as.matrix(y)
		firm <- unique(n.ind)
		n.firm <- length(firm)
		t.firm <- sapply(1:n.firm,function(i){length(which(n.ind==firm[i]))})
		
		## Other objects of interest
		nt <- length(y)
		n <- length(y)
		x <- as.matrix(x)
		q <- ncol(x)
		q1 <- q+1
		qc <- length(subset(data.type,data.type==0))
		qc1 <- qc+1
		qc.zero <- c(1,rep(0,qc))
				
		ones <- rep(1,nt)
		ones1 <- rep(1,n-1)
		epsilon <- 0.00001

		thetahat <- matrix(0,n,q1)

		## Here loo is actually leave-one-firm out

 		if (loo==1){

			for(j in 1:n.firm){ 

 				xl <- sum(t.firm[1:j]) - t.firm[j] + 1
				xu <- sum(t.firm[1:j])

				for (jj in 1:t.firm[j]){

					XX <- rep(1,nt-t.firm[j])
					KK <- rep(1,nt-t.firm[j])

					for (jjj in 1:q){
       
						if(data.type[jjj]==0){				
					
							dx <- (x[-(xl:xu),jjj] - x[(xl+jj-1),jjj])/h[jjj]
							KK <- KK*kk(dx)

							xt <- (x[-(xl:xu),jjj] - x[(xl+jj-1),jjj])
							XX <- cbind(XX,xt)

						}

						if(data.type[jjj]==1){

							dx <- (x[-(xl:xu),jjj] - x[(xl+jj-1),jjj])
							KK <- KK*kku(dx,h[jjj])

						}

						if(data.type[jjj]==2){

							dx <- (x[-(xl:xu),jjj] - x[(xl+jj-1),jjj])
							KK <- KK*kko(dx,h[jjj])	

						}

					}

				XK <- rep(1,nt-t.firm[j])*KK

				## dimension of XX is qc, not q
				cntxx <- 2	

				for (jjj in 1:q){
	
					if(data.type[jjj]==0){
						
						XK <-cbind(XK,XX[,cntxx]*KK)

						cntxx <- cntxx + 1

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

				XKY <- XK%*%y[-(xl:xu)]

 	      		thetahat.estimate <- XKXI%*%XKY	
				thetahat.estimate <- t(thetahat.estimate)
				thetahat[xl+jj-1,] <- thetahat.estimate

			}

		}

		return.list <- list(fitted=thetahat[,1])
		return(return.list)

		}

		if(loo==0){

			for(j in 1:n){ 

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
				cntxx  <- 2

				for (jj in 1:q){

					if(data.type[jj]==0){	

						XK <-cbind(XK,XX[,cntxx]*KK)

						cntxx <- cntxx + 1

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

 	      	thetahat.estimate <- XKXI%*%XKY	

			## Expanding the matrix so that I can also put in discrete	
			thetahat[j,1] <- thetahat.estimate[1]

			## Gradient estimates for discrete 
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

		return.list <- list(fitted=thetahat[,1],gradient=thetahat[,2:q1],h=h)
		return(return.list)

		}

	}


############################################################################

## Bandwidth Selectors (Each estimator for each type)

############################################################################

	## LSCV - LCLS
	lcls.pooled.lscv <- function(h,y,x,n.ind=n.ind,t.ind=t.ind){
 
 		if(min(h) <= 0){
 
 			return(.Machine$double.xmax)
 
 		} else {

			thetahat.loo<-lcls.pooled(y,x,h,n.ind,t.ind,loo=1)
     			mhat<-thetahat.loo$mhat
 			
 			return(sum((y - mhat)^2)/nt)
 
 		}
 
 	}

	## LSCV - LLLS
	llls.pooled.lscv <- function(h,y,x,n.ind=n.ind,t.ind=t.ind){
 
 		if(min(h) <= 0){
 
 			return(.Machine$double.xmax)
 
 		} else {

			thetahat.loo<-llls.pooled(y,x,h,n.ind,t.ind,loo=1)
     			mhat<-thetahat.loo$mhat
 			
 			return(sum((y - mhat)^2)/nt)
 
 		}
 
 	}

	## LSCV
	llwls.lscv <- function(h,y,x,n.ind=n.ind,t.ind=t.ind,sig1.sq=sig1.sq,sigv.sq=sigv.sq){
 
 		if(min(h) <= 0){
 
 			return(.Machine$double.xmax)
 
 		} else {

			thetahat.loo<-llwls(y,x,h,n.ind,t.ind,sig1.sq,sigv.sq,loo=1)
     			mhat<-thetahat.loo$mhat
 			
 			return(sum((y - mhat)^2)/nt)
 
 		}
 
 	}

	## LSCV
	wang.lscv <- function(h,y,x,m.initial=m.initial,n.ind=n.ind,t.ind=t.ind,sig1.sq=sig1.sq,sigv.sq=sigv.sq){
 
 		if(min(h) <= 0){
 
 			return(.Machine$double.xmax)
 
 		} else {

			thetahat.loo<-wang(y,x,h,m.initial,n.ind,t.ind,sig1.sq,sigv.sq,loo=1)
     			mhat<-thetahat.loo$mhat
 			
 			return(sum((y - mhat)^2)/nt)
 
 		}
 
 	}

	## LSCV
	npfe.lscv <- function(h,y,x,m.initial=m.initial,n.ind=n.ind,t.ind=t.ind,sigv.sq=sigv.sq){
 
 		if(min(h) <= 0){
 
 			return(.Machine$double.xmax)
 
 		} else {

			thetahat.loo<-npfe(y=y,x=x,h=h,m.initial=m.initial,n.ind=n.ind,t.ind=t.ind,sigv.sq=sigv.sq,loo=1)
     			mhat <- thetahat.loo$mhat
			mhat <- mhat + (mean(y)-mean(mhat))
 			
 			return(sum((y - mhat)^2)/nt)
 
 		}
 
 	}

	## Racine and Li
	llls.panel.discrete.lscv <- function(h,y,x,data.type=data.type,
											n.ind=n.ind,t.ind=t.ind){
 
 		if(min(h) <= 0){
 
 			return(.Machine$double.xmax)
 
 		} else {

			thetahat.loo<-llls.panel.discrete(y,x,h,data.type,n.ind,t.ind,loo=1)
     			mhat <- thetahat.loo$fitted
 			
 			return(sum((y - mhat)^2)/nt)
 
 		}
 
 	}

############################################################################

## Testing procedures

############################################################################

	## Baltagi, Hidalgo and Li (1996) Test for poolability
	bhl.test <- function(y,x,bw=NULL,n.ind,t.ind,nb=399){

		n <- length(y)
		nt <- n
		x <- as.matrix(x)
		q <- ncol(x)
		ones <- rep(1,n)
	
		firm <- unique(n.ind)
		n.firm <- length(firm)
		t.firm <- sapply(1:n.firm,function(i){length(which(n.ind==firm[i]))})

		## Estimate bandwidths for x if not given
		if(is.null(bw)==TRUE){ 

			## Rule of Thumb
			bw.start <- numeric(q)

			for (j in 1:q){

				bw.start[j] <- 1.06*sd(x[,j])*n^(-1/(4+q))

			}

			lower <- rep(0,q)
			upper <- 5*sd(x)


			bw.optim <- bobyqa(bw.start,lcls.lscv, lower, upper, 
						control = list(npt = 4*n), y=y, x=x)

			bw <- bw.optim$par

		}

		## Nonparametric estimation
		np.model <- lcls(y=y,x=x,h=bw)
		np.resid <- y - np.model[,1]

		eit <- np.resid - mean(np.resid)

		## Creating and storing the kernel matricies
		KK.store <- matrix(0,nrow=n,ncol=n)

		## starting the loop for the storage
		for (j in 1:n){

			KK <- ones

			for (jj in 1:q){
       
				dx <- (x[,jj] - x[j,jj])/bw[jj]
				KK <- KK*kk(dx)

			}

			KK.store[,j] <- KK
		
		}

		## creating product bandwidths
		bw.prod <- 1

		for (j in 1:q){
			bw.prod <- bw.prod*bw[j]
		}

		## Multivariate densities
		fxit <- solve((n-1)*bw.prod)*colSums(KK.store)

		## Calculating the value for Jn	
		j.sum <- 0
		s.sum <- 0

		for (j in 1:length(unique(t.ind))){

			ejt <- eit[which(t.ind == t.ind[j])]
			fxjt <- fxit[which(t.ind == t.ind[j])]
			kkjt <- KK.store[which(t.ind == t.ind[j])]

			## It's sufficient to make one element zero
			ejt[j] <- 0
			fxjt[j] <- 0
			kkjt[j] <- 0 

			j.sum.temp <- sum(eit[j]*fxit[j]*ejt*fxjt*kkjt)
			j.sum <- j.sum + j.sum.temp

			s.sum.temp <- sum((eit[j]^2)*(fxit[j]^2)*(ejt^2)*(fxjt^2)*(kkjt^2))
			s.sum <- s.sum + s.sum.temp

		}

		## scaled and non-scaled test statitics
		tstat.un <- solve(n*(n.firm-1)*bw.prod)*j.sum
		sn <- solve(n*(n.firm-1)*bw.prod)*s.sum ## not right for t^2
		tstat.norm <- solve(sqrt(2*sn))*(n.firm*(bw.prod^2)*tstat.un)

		## Bootstrap test statistic
		boot.tstat.un <- numeric(nb)
		boot.tstat.norm <- numeric(nb)

		for (jj in 1:nb){

   			## Wild bootstrap
			unif <- runif(length(np.resid),0,1)

			a <- (1-sqrt(5))/2
			prob.a <- (sqrt(5)+1)/(2*sqrt(5))
			b <- (1+sqrt(5))/2

			resid.star <- ifelse(unif <= prob.a, a*np.resid, b*np.resid)

    			y.new <- np.model[,1]+resid.star

			## Estimation 
			thetahat.star <- lcls(y=y.new,x=x,bw)
			mhat.star <- thetahat.star[,1]
			resid.star <- y.star-mhat.star

			## Begin calculating the test statistic again
			## fxit does not change so no need to recalculate
			eit <- resid.star

			## Calculating the value for Jn	
			j.sum <- 0
			s.sum <- 0

			for (j in 1:length(unique(t.ind))){

				ejt <- eit[which(t.ind == t.ind[j])]
				fxjt <- fxit[which(t.ind == t.ind[j])]
				kkjt <- KK.store[which(t.ind == t.ind[j])]

				## It's sufficient to make one element zero
				ejt[j] <- 0
				fxjt[j] <- 0
				kkjt[j] <- 0 

				j.sum.temp <- sum(eit[j]*fxit[j]*ejt*fxjt*kkjt)
				j.sum <- j.sum + j.sum.temp

				s.sum.temp <- sum((eit[j]^2)*(fxit[j]^2)*(ejt^2)*(fxjt^2)*(kkjt^2))
				s.sum <- s.sum + s.sum.temp

			}

			boot.tstat.un[jj] <- solve(n*(n.firm-1)*bw.prod)*j.sum
			sn <- solve(n*(n.firm-1)*bw.prod)*s.sum ## not right for t^2
			boot.tstat.norm[jj] <- solve(sqrt(2*sn))*(n.firm*(bw.prod^2)*boot.tstat.un[jj])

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

	## Functional form test -- Henderson, Carroll and Li (2008)
	## If you want higher-order terms, you need to specify the full matrix in x.p
	np.ff.ls <- function(y,x,x.p=NULL,bw=NULL,n.ind,t.ind,nb=399){

		nt <- length(y)
		n <- length(y)
		x <- as.matrix(x)
		q <- ncol(x)
		ones <- rep(1,n)

		firm <- unique(n.ind)
		n.firm <- length(firm)
		t.firm <- sapply(1:n.firm,function(i){length(which(n.ind==firm[i]))})

		## Initial estimate for HCL (2008)
		## Polynomial estimator which eliminates fixed effects
		xx.temp <- matrix(0,nrow=nt,ncol=q*4)	
		xx.eval <- matrix(0,nrow=nt,ncol=q*4)
		yy <- matrix(0,nrow=nt,ncol=1)
		mm <- matrix(0,nrow=nt,ncol=1)

		for (j in 1:n.firm){

 			xl <- sum(t.firm[1:j]) - t.firm[j] + 1
			xu <- sum(t.firm[1:j])

			for (jj in 1:q){

				xx.temp[(xl:xu),((jj-1)*4+1):(jj*4)] <- cbind((x[(xl:xu),jj] - x[xl,jj]),
 										(x[(xl:xu),jj]^2 - x[xl,jj]^2),
										(x[(xl:xu),jj]^3 - x[xl,jj]^3),
										(x[(xl:xu),jj]^4 - x[xl,jj]^4))

				xx.eval[(xl:xu),((jj-1)*4+1):(jj*4)] <- cbind(x[(xl:xu),jj],x[(xl:xu),jj]^2,
										x[(xl:xu),jj]^3,x[(xl:xu),jj]^4)

			}

			yy[(xl:xu)] <- y[(xl:xu)] - y[xl]

		}

		bxx <- solve(t(xx.temp)%*%xx.temp)%*%(t(xx.temp)%*%yy)
		m.poly.initial <- xx.eval%*%bxx

		## Calculating sigv
		for (j in 1:n.firm){

 			xl <- sum(t.firm[1:j]) - t.firm[j] + 1
			xu <- sum(t.firm[1:j])

			mm[(xl:xu)] <- m.poly.initial[(xl:xu)] - m.poly.initial[xl]

		}
	
		sigv.sq <- (sum((yy-mm)^2))/(2*nt-2*n.firm)

		if(is.null(x.p)==TRUE){
			x.p<-x
		}

		qx <- ncol(x.p)
 
		## Estimate bandwidths if not given
		if(is.null(bw)==TRUE){

			## Rule of Thumb
			bw.start <- rep(1,q)

			for (j in 1:q){

				bw.start[j] <- 1.06*sd(x[,j])*n^(-1/(4+q))

			}

			lower <- rep(0,q)
			upper <- rep(1,q)
			for (j in 1:q){ 
				upper[j] <- 5*sd(x[j])
			}

			bw.optim <- bobyqa(bw.start,npfe.lscv,lower,upper,
						control = list(npt = 4*nt),
						y=y,x=x,
						m.initial=m.poly.initial,
						n.ind=n.ind,t.ind=t.ind,
						sigv.sq=sigv.sq)	


			bw <- bw.optim$par

		}

		thetahat <- npfe(y=y,x=x,h=bw,m.initial=m.poly.initial,n.ind,t.ind,sigv.sq=sigv.sq)
		mhat <- thetahat$mhat
#		mhat <- mhat + (mean(y) - mean(mhat))

		## Parametric Estimation: First (Long) Difference
		xx.eval.fe <- matrix(0,nrow=nt,ncol=qx)

		for (j in 1:n.firm){

 			xl <- sum(t.firm[1:j]) - t.firm[j] + 1
			xu <- sum(t.firm[1:j])

			for (jj in 1:qx){

				xx.eval.fe[(xl:xu),jj] <- x.p[(xl:xu),jj]- x.p[xl,jj]

			}

		}

		b.fe <- solve(t(xx.eval.fe)%*%xx.eval.fe)%*%(t(xx.eval.fe)%*%yy)
		y.fe <- x.p%*%b.fe
		resid.fe <- y - y.fe
		resid.fe <- resid.fe - mean(resid.fe)
		resid <- resid.fe

		## Calculate the test statistic
		tstat <- sum((y.fe-mhat)^2)/nt

		## Bootstrap procedure
		boot.tstat <- numeric(nb)

		for (jj in 1:nb){

    			## Wild bootstrap
			unif <- runif(length(resid),0,1)

			## Rademacher weights: Davidson and Flachaire (2008)
			a <- -1
			prob.a <- 0.5
			b <- 1

			resid.star <- ifelse(unif <= prob.a, a*resid, b*resid)

    			y.star <- y.fe+resid.star
			yy.star <- numeric(nt)

			for (j in 1:n.firm){

 				xl <- sum(t.firm[1:j]) - t.firm[j] + 1
				xu <- sum(t.firm[1:j])

				yy.star[(xl:xu)] <- y.star[(xl:xu)] - y.star[xl]

			}

			bxx.star <- solve(t(xx.temp)%*%xx.temp)%*%(t(xx.temp)%*%yy.star)
			m.initial.star <- xx.eval%*%bxx.star

			thetahat.star <- npfe(y=y.star,x=x,h=bw,m.initial=m.initial.star,n.ind,t.ind,sigv.sq=sigv.sq)
			mhat.star <- thetahat.star$mhat
#			mhat.star <- mhat.star + (mean(y.star) - mean(mhat.star))

			## Parametric Estimation: First (Long) Difference
			b.fe.star <- solve(t(xx.eval.fe)%*%xx.eval.fe)%*%(t(xx.eval.fe)%*%yy.star)
			y.fe.star <- x.p%*%b.fe.star

			boot.tstat[jj] <- sum((y.fe.star-mhat.star)^2)/nt

		}

		## Calculate p-value
		rank.tstat <- rank(c(tstat,boot.tstat))

		## p-values
		p.value <- 1-(rank.tstat[1]/(nb+1))

		## Listing items to send back
		return.list <- list(tstat=tstat,p.value=p.value,boot.tstat=boot.tstat,bw=bw,nb=nb)

		return(return.list)

	}

	## NP Hausman Test -- Henderson, Carroll and Li (2008)
	nphtest <- function(y,x,h,n.ind,t.ind,nb=399){

		firm <- unique(n.ind)
		n.firm <- length(firm)
		t.firm <- sapply(1:n.firm,function(i){length(which(n.ind==firm[i]))})
	
		nt <- length(y)
		n <- nt
		x <- as.matrix(x)
		q <- ncol(x)
		ones <- rep(1,n)

		## Parameters for the wild bootstrap
		a <- (1-sqrt(5))/2
		prob.a <- (sqrt(5)+1)/(2*sqrt(5))
		b <- (1+sqrt(5))/2
	
		xx.temp <- matrix(0,nrow=nt,ncol=q*4)	
		xx.eval <- matrix(0,nrow=nt,ncol=q*4)
		yy <- matrix(0,nrow=nt,ncol=1)
		mm <- matrix(0,nrow=nt,ncol=1)

		for (j in 1:n.firm){

 			xl <- sum(t.firm[1:j]) - t.firm[j] + 1
			xu <- sum(t.firm[1:j])

			for (jj in 1:q){

				xx.temp[(xl:xu),((jj-1)*4+1):(jj*4)] <- cbind((x[(xl:xu),jj] - x[xl,jj]),
 										(x[(xl:xu),jj]^2 - x[xl,jj]^2),
										(x[(xl:xu),jj]^3 - x[xl,jj]^3),
										(x[(xl:xu),jj]^4 - x[xl,jj]^4))

				xx.eval[(xl:xu),((jj-1)*4+1):(jj*4)] <- cbind(x[(xl:xu),jj],x[(xl:xu),jj]^2,
										x[(xl:xu),jj]^3,x[(xl:xu),jj]^4)

			}

			yy[(xl:xu)] <- y[(xl:xu)] - y[xl]

		}

		bxx <- solve(t(xx.temp)%*%xx.temp)%*%(t(xx.temp)%*%yy)
		m.initial.fe <- xx.eval%*%bxx
		m.resid <- y - m.initial.fe

		## Calculating sigv
		for (j in 1:n.firm){

			mm[(xl:xu)] <- m.initial.fe[(xl:xu)] - m.initial.fe[xl]

		}
	
		sigv.sq.fe <- sum((yy-mm)^2)/(2*nt-2*n.firm)
	
		## Calculate initial value of the unknown function using llls
		## estimator for m.initial.re
		thetahat.initial <- llls.pooled(y,x,h,n.firm,t.firm)
		m.initial.re <- thetahat.initial$mhat
		m.resid.re <- y - m.initial.re

		## Creating and storing the kernel matricies
		kk.store <- matrix(0,nrow=n,ncol=n)

		## starting the loop for the storage
		for (j in 1:n){

			KK <- ones

			for (jj in 1:q){
       
				dx <- (x[,jj] - x[j,jj])/h[jj]
				KK <- KK*kk(dx)

			}

			kk.store[,j] <- KK
		
		}
	
		## Calculating omega
		## Check first if the data are balanced
		if(length(unique(t.firm))==1){

			n <- n.firm
			t <- t.firm[1]

			## Baltagi matrices
			pee <- kronecker(diag(1,n),matrix(1/t,nrow=t,ncol=t))
			que <- kronecker(diag(1,n),(diag(1,t)-matrix(1/t,nrow=t,ncol=t)))

			sig1.sq <- (t(m.resid.re)%*%pee%*%m.resid.re)/sum(diag(pee))
			sigv.sq <- (t(m.resid.re)%*%que%*%m.resid.re)/sum(diag(que))

		} else {

			## Baltagi matrices
			pee <- matrix(0,nrow=nt,ncol=nt)
			que <- matrix(0,nrow=nt,ncol=nt)
		
			for (jj in 1:n.firm){

 				xl <- sum(t.firm[1:jj]) - t.firm[jj] + 1
				xu <- sum(t.firm[1:jj])

				pee[(xl:xu),(xl:xu)] <- matrix(1/t.firm[jj],nrow=t.firm[jj],ncol=t.firm[jj])
				que[(xl:xu),(xl:xu)] <- diag(1,t.firm[jj])-matrix(1/t.firm[jj],nrow=t.firm[jj],ncol=t.firm[jj])

			}

			sig1.sq <- solve(sum(diag(pee)))%*%(t(m.resid.re)%*%pee%*%m.resid.re)
			sigv.sq <- solve(sum(diag(que)))%*%(t(m.resid.re)%*%que%*%m.resid.re)
		}

		## Construct random effects estimator
		theta.tilde <- wang(y=y,x=x,h=h,m.initial=m.initial.re,n.ind=n.ind,t.ind=t.ind,sigv.sq=sigv.sq,sig1.sq=sig1.sq)
		mhat.re <- theta.tilde$mhat
		resid.re <- y - mhat.re

		thetahat <- npfe(h=h,y=y,x=x,m.initial=m.initial.fe,n.ind=n.ind,t.ind=t.ind,sigv.sq=sigv.sq.fe)
		mhat <- thetahat$mhat
		mhat.fe <- mhat + (mean(y) - mean(mhat))
		resid.fe <- y - mhat.fe
		eit <- resid.fe

		## Calculate the test statistic
		e.kk.store <- numeric(nt)
	
		for (j in 1:nt){

			temp.kk.store <- kk.store[j,]
			temp.kk.store[j] <- 0
			e.kk.store[j] <- sum(eit*temp.kk.store)

		}

		tn <- mean(eit*e.kk.store)/(nt-1)

		## Boostrap test statistic
		resid <- eit
		boot.tn <- numeric(nb)
	
		for (jj in 1:nb){

    			## Wild bootstrap
			unif <- runif(length(resid),0,1)

			resid.star <- ifelse(unif <= prob.a, a*resid.re, b*resid.re)

    			y.star <- mhat.re+resid.star

			## Random Effects 
			thetatilde.star <- wang(y=y.star,x=x,h=h,m.initial=m.initial.re,n.ind=n.ind,t.ind=t.ind,sigv.sq=sigv.sq,sig1.sq=sig1.sq)
			mhat.re.star <- thetatilde.star$mhat
			eit.star <- y.star - mhat.re.star

			## Calculate the test statistic
			e.kk.store <- numeric(nt)
	
			for (j in 1:nt){
	
				temp.kk.store <- kk.store[j,]
				temp.kk.store[j] <- 0
				e.kk.store[j] <- sum(eit.star*temp.kk.store)

			}

			boot.tn[jj] <- solve(nt*(nt-1))*(sum(eit.star*e.kk.store))

		}

		tn.rank <- rank(c(tn,boot.tn))
		p.value <- 1-(tn.rank[1]/(nb+1))
	
		return(list(tstat=tn,p.value=p.value,boot.tstat=boot.tn))
	}


