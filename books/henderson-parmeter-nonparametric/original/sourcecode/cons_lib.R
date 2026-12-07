## This code is taken directly from the source code of
## Du, Parmeter and Racine (2013) Statistica Sinica
## It uses the np package of Hayfield and Racine (2008)

## $Id: cons_lib.R,v 1.5 2009/01/23 18:48:21 jracine Exp jracine $

## This function returns the weight matrix for a local polynomial
## mean, gradient of pth order, or cross-partial. The function
## supports mixed data types. It presumes that Y is in column 1. Basic
## error checking is undertaken. j.reg= strips off weights for mean
## (1), partials up to order p, and cross-partials. All partials and
## cross partials are wrt continuous regressors, and cross-partials
## require k > 1 and p > 1. Shrinking towards the local constant mean,
## first, and second partial derivatives is implemented for regions
## where the local polynomial estimator is ill-conditioned (sparse
## data, small h etc.).

Aymat.lp <- function(j.reg=0,
                     mydata.train=NULL,
                     mydata.eval=NULL,
                     bws=NULL,
                     p=0,
                     shrink=TRUE,
                     warning.immediate=TRUE) {

  ## Basic error checking...

  if(is.null(mydata.train)) stop("You must provide training data")
  if(is.null(mydata.eval)) mydata.eval <- mydata.train
  if(is.null(bws)) stop("You must provide a bandwidth object")

  y <- mydata.train[,1]

  n.train=nrow(mydata.train)
  n.eval=nrow(mydata.eval)

  X.train <- as.data.frame(mydata.train[,-1])
  names(X.train) <- names(mydata.train)[-1]

  ## Check whether it appears that X.eval has no y in column 1...

  if(ncol(mydata.eval)==(ncol(mydata.train)-1)) {
    X.eval <- as.data.frame(mydata.eval)
    names(X.eval) <- names(mydata.eval)
  } else {
    X.eval <- as.data.frame(mydata.eval[,-1])
    names(X.eval) <- names(mydata.eval)[-1]
  }

  ## Check whether it appears that training and evaluation data are
  ## conformable...

  if(ncol(X.train)!=ncol(X.eval))
    stop("Error: training and evaluation data have unequal number of columns\n")

  X.col.numeric <- sapply(1:ncol(X.train),function(i){is.numeric(X.train[,i])})

  ## k represents the number of numeric regressors, this will return
  ## zero if there are none

  k <- ncol(as.data.frame(X.train[,X.col.numeric]))

  ## Determine the number of cross-product terms. It depends on the
  ## number of numeric regressors and on the order of the
  ## polynomial. The cross products can max out when p > k, p must be
  ## greater than one.
  
  num.cp <- 0

  if(k > 0) {
    X.train.numeric <- as.data.frame(X.train[,X.col.numeric])
    X.eval.numeric <- as.data.frame(X.eval[,X.col.numeric])
    if(p>=2 && k>=2) for(i in 2:min(k,p)) num.cp <- num.cp + ncol(combn(1:k,i))
  }

  if(j.reg<0||j.reg>(p*k+num.cp))
    stop(paste("Error: j.reg (integer) is invalid\n[min = ", 0, ", max = ",  p*k+num.cp, "]\n",sep=""))

  if(p < 0) 
    stop(paste("Error: p (order of polynomial) must be a non-negative integer\np is (", p, ")\n",sep=""))

  Aymat <- matrix(NA,nrow=n.eval,ncol=n.train)

  iota <- rep(1,n.train)

  ## If there are no continuous regressors the local polynomial
  ## estimator collapses to the local constant estimator.
  
  if(k==0) {
    W <- as.matrix(iota)
  } else {
    ## First column will always be one if we create W this way
    W <- matrix(1,n.train,p*k+1+num.cp)
  }

  for(j in 1:n.eval) {

    if(k > 0 && p > 0) {
      ## Check that we are not conducting local constant
      ## estimation. If we are not (k>0) then create X_{ij}-x_{j},
      ## i=1,..,n.train for the numeric regressors

      X.eval.numeric.diff <- X.eval.numeric[rep(j,n.train),]

      ## If there is only one numeric regressor there are no
      ## crossproducts, but there are always the polynomial terms up
      ## to order p
      l.beg <- 1
      for(l in 1:p) {
        ## Compute the direct polynomial terms. Note that the first
        ## column of W is iota.
        W[,((l-1)*k+2):(l*k+1)] <- as.matrix(X.train.numeric**l)-
          as.matrix(X.eval.numeric.diff**l)
        ## Compute the cross-product terms - this requires that k > 1
        
        if(k >= 2 && l >= 2 && l <= k) {
          l.end <- l.beg + ncol(as.matrix(combn(1:k,l))) -1
      
          ## Initialize the cross-product terms if l <= k
          ## ncol(combn(1:k,l))) columns taken which shrinks as l
          ## increases...
          
          W[,(p*k+1+l.beg):(p*k+1+l.end)] <- as.matrix(X.train.numeric[,combn(1:k,l)[1,]])
          W.tmp <- as.matrix(X.eval.numeric.diff[,combn(1:k,l)[1,]])
          ## Generate cross-products
          for(jj in 2:l) {
            W[,(p*k+1+l.beg):(p*k+1+l.end)] <- W[,(p*k+1+l.beg):(p*k+1+l.end)]*
              as.matrix(X.train.numeric[,combn(1:k,l)[jj,]])
            W.tmp <- W.tmp*as.matrix(X.eval.numeric.diff[,combn(1:k,l)[jj,]])
          }

          W[,(p*k+1+l.beg):(p*k+1+l.end)] <- W[,(p*k+1+l.beg):(p*k+1+l.end)]-W.tmp
          l.beg <- l.end + 1
        }
      }
    }

    if(p == 0) {

      Wmat.sum <- npksum(exdat=X.eval[j,],
                         txdat=X.train,
                         bws=bws$bw,
                         ukertype="liracine",
                         okertype="liracine")$ksum

    } else {

      Wmat.sum <- npksum(exdat=X.eval[j,],
                         txdat=X.train,
                         tydat=W,
                         weights=W,
                         bws=bws$bw,
                         ukertype="liracine",
                         okertype="liracine")$ksum[,,1]

    }

    ## Same in both cases as we need to unroll hence incorporate W
    ## below. We switch roles of tx and ex to get vector instead of
    ## sum. K is a vector of length n.train.

    K <- npksum(txdat=X.eval[j,],
                exdat=X.train, 
                bws=bws$bw,
                ukertype="liracine",
                okertype="liracine")$ksum

    ## p == 0

    Wmat.sum <- as.matrix(Wmat.sum)

    nc <- ncol(Wmat.sum)

    ## No singularity problems...

    if(tryCatch(Wmat.sum.inv <- as.matrix(solve(Wmat.sum)),
                error = function(e){
                  return(matrix(FALSE,nc,nc))
                })[1,1]!=FALSE) {
      
      Aymat[j,] <- sapply(1:n.train,
                          function(i){(Wmat.sum.inv %*% W[i,]*K[i]*y[i])[(j.reg+1)]})
      
    } else {
      
      if(shrink==FALSE) {
        
        ## If we do not explicitly engage ridging then we do not fail
        ## and terminate, rather, we return NA when Wmat.sum is
        ## singular
        
        Aymat[j,] <- NA

      } else {
        
        ## Ridging

        epsilon <- 1/n.train
        ridge <- 0
        
        while(tryCatch(as.matrix(solve(Wmat.sum+diag(rep(ridge,nc)))),
                       error = function(e){
                       return(matrix(FALSE,nc,nc))
                       })[1,1]==FALSE) {
          ridge <- ridge + epsilon
        }

        Wmat.sum.inv <- as.matrix(solve(Wmat.sum+diag(rep(ridge,nc))))

        ## Add for debugging...

        warning(paste("Ridging obs. ", j, ", ridge = ", signif(ridge,6),sep=""),immediate.=warning.immediate,call.=!warning.immediate)

        ## Now we will create matrices for ridging the mean, first,
        ## and second derivatives (the latter only when p>=2). For
        ## column 1, ridging for the mean. For columns 2:k+1 the first
        ## partial, etc.

        if(p ==1 ) {
          
          Ridge.mat <- matrix(0,nrow=n.train,ncol=(k+1))
          
        } else {
          
          Ridge.mat <- matrix(0,nrow=n.train,ncol=(2*k+1))
          
        }
        
        ## Now for the mean - here we explicitly use y*K

        M.vector <- y*K
        sK <- max(.Machine$double.eps,sum(K))
      
        g.hat.weights <- M.vector/sK
    
        Ridge.mat[,1] <- ridge*g.hat.weights

        ## First partials... note that this presumes a second order
        ## gaussian kernel.

        for(m in 1:k) {
          
          h <- max(.Machine$double.eps,bws$bw[X.col.numeric][m])
          Z <- (as.data.frame(X.train[,X.col.numeric])[,m]-as.data.frame(X.eval[j,X.col.numeric])[,m])/h
    
          M.1.vector <- M.vector*Z/h
          K.1.vector <- K*Z/h
    
          sK1divsK <- sum(K.1.vector)/sK
    
          fp.hat.weights <- M.1.vector/sK-g.hat.weights*sK1divsK

          Ridge.mat[,m+1] <- ridge*fp.hat.weights

          ## Second derivatives only when p >= 2
          
          if(p >= 2) {

            K.2.vector <- K*(Z^2-1)/h^2
            sK2divsK <- sum(K.2.vector)/sK
            M.2.vector <- M.vector*(Z^2-1)/(h^2)

            sp.hat.weights <- M.2.vector/sK -
              M.1.vector/sK*sK1divsK -
                fp.hat.weights*sK1divsK -
                  g.hat.weights*(sK2divsK-sK1divsK^2)
                
            Ridge.mat[,k+m+1] <- ridge*sp.hat.weights
            
          }
          
        }

        Aymat[j,] <- sapply(1:n.train,
                            function(i){
                              WKy <- W[i,]*K[i]*y[i]
                              ## Mean
                              WKy[1] <- WKy[1] + Ridge.mat[i,1]
                              ## First partials
                              WKy[2:(k+1)] <- WKy[2:(k+1)] + Ridge.mat[i,2:(k+1)]
                              ## Second partials if p >= 2
                              if(p >= 2) WKy[(k+2):(2*k+1)] <- WKy[(k+2):(2*k+1)] + Ridge.mat[(k+2):(2*k+1)]
                              WKinvWKy <- Wmat.sum.inv %*% WKy
                              return(WKinvWKy[(j.reg+1)])
                            })

      }
      
    }

  }

  return(n.train*Aymat)

}

lpreg <- function(mydata.train=NULL,
                  mydata.eval=NULL,
                  bws=NULL,
                  p=0,
                  loo=FALSE,
                  shrink=TRUE,
                  warning.immediate=TRUE) {

  ## Basic error checking...

  if(is.null(mydata.train)) stop("You must provide training data")
  if(is.null(mydata.eval)) mydata.eval <- mydata.train
  if(is.null(bws)) stop("You must provide a bandwidth object")

  y <- mydata.train[,1]

  n.train=nrow(mydata.train)
  n.eval=nrow(mydata.eval)

  X.train <- as.data.frame(mydata.train[,-1])
  names(X.train) <- names(mydata.train)[-1]

  ## Check whether it appears that X.eval has no y in column 1...

  if(ncol(mydata.eval)==(ncol(mydata.train)-1)) {
    X.eval <- as.data.frame(mydata.eval)
    names(X.eval) <- names(mydata.eval)
  } else {
    X.eval <- as.data.frame(mydata.eval[,-1])
    names(X.eval) <- names(mydata.eval)[-1]
  }

  ## Check whether it appears that training and evaluation data are
  ## conformable...

  if(ncol(X.train)!=ncol(X.eval))
    stop("Error: training and evaluation data have unequal number of columns\n")

  X.col.numeric <- sapply(1:ncol(X.train),function(i){is.numeric(X.train[,i])})

  ## k represents the number of numeric regressors, this will return
  ## zero if there are none

  k <- ncol(as.data.frame(X.train[,X.col.numeric]))

  ## Determine the number of cross-product terms. It depends on the
  ## number of numeric regressors and on the order of the
  ## polynomial. The cross products can max out when p > k, p must be
  ## greater than one.
  
  num.cp <- 0

  if(k > 0) {
    X.train.numeric <- as.data.frame(X.train[,X.col.numeric])
    X.eval.numeric <- as.data.frame(X.eval[,X.col.numeric])
    if(p>=2 && k>=2) for(i in 2:min(k,p)) num.cp <- num.cp + ncol(combn(1:k,i))
  }

  if(p < 0) 
    stop(paste("Error: p (order of polynomial) must be a non-negative integer\np is (", p, ")\n",sep=""))

  Aymat <- matrix(NA,nrow=n.eval,ncol=(p*k+1+num.cp))

  iota <- rep(1,n.train)

  ## If there are no continuous regressors the local polynomial
  ## estimator collapses to the local constant estimator.
  
  if(k==0) {
    W <- as.matrix(iota)
  } else {
    ## First column will always be one if we create W this way
    W <- matrix(1,n.train,p*k+1+num.cp)
  }

  for(j in 1:n.eval) {

    if(k > 0 && p > 0) {
      ## Check that we are not conducting local constant
      ## estimation. If we are not (k>0) then create X_{ij}-x_{j},
      ## i=1,..,n.train for the numeric regressors

      X.eval.numeric.diff <- X.eval.numeric[rep(j,n.train),]

      ## If there is only one numeric regressor there are no
      ## crossproducts, but there are always the polynomial terms up
      ## to order p
      l.beg <- 1
      for(l in 1:p) {
        ## Compute the direct polynomial terms. Note that the first
        ## column of W is iota.
        W[,((l-1)*k+2):(l*k+1)] <- as.matrix(X.train.numeric**l)-
          as.matrix(X.eval.numeric.diff**l)
        ## Compute the cross-product terms - this requires that k > 1
        
        if(k >= 2 && l >= 2 && l <= k) {
          l.end <- l.beg + ncol(as.matrix(combn(1:k,l))) -1
      
          ## Initialize the cross-product terms if l <= k
          ## ncol(combn(1:k,l))) columns taken which shrinks as l
          ## increases...
          
          W[,(p*k+1+l.beg):(p*k+1+l.end)] <- as.matrix(X.train.numeric[,combn(1:k,l)[1,]])
          W.tmp <- as.matrix(X.eval.numeric.diff[,combn(1:k,l)[1,]])
          ## Generate cross-products
          for(jj in 2:l) {
            W[,(p*k+1+l.beg):(p*k+1+l.end)] <- W[,(p*k+1+l.beg):(p*k+1+l.end)]*
              as.matrix(X.train.numeric[,combn(1:k,l)[jj,]])
            W.tmp <- W.tmp*as.matrix(X.eval.numeric.diff[,combn(1:k,l)[jj,]])
          }

          W[,(p*k+1+l.beg):(p*k+1+l.end)] <- W[,(p*k+1+l.beg):(p*k+1+l.end)]-W.tmp
          l.beg <- l.end + 1
        }
      }
    }

    if(loo == FALSE) {

      if(p == 0) {

        K <- npksum(exdat=X.eval[j,],
                    txdat=X.train,
                    tydat=y,
                    bws=bws$bw,
                    ukertype="liracine",
                    okertype="liracine")$ksum
        
        Wmat.sum <- npksum(exdat=X.eval[j,],
                           txdat=X.train,
                           bws=bws$bw,
                           ukertype="liracine",
                           okertype="liracine")$ksum

      } else {

        K <- npksum(exdat=X.eval[j,],
                    txdat=X.train,
                    weights=W,
                    tydat=y,
                    bws=bws$bw,
                    ukertype="liracine",
                    okertype="liracine")$ksum
      
        Wmat.sum <- npksum(exdat=X.eval[j,],
                           txdat=X.train,
                           tydat=W,
                           weights=W,
                           bws=bws$bw,
                           ukertype="liracine",
                           okertype="liracine")$ksum[,,1]

      }
      
    } else {
      
      if(p == 0) {

        K <- npksum(exdat=X.eval[j,],
                    txdat=X.train[-j,],
                    tydat=y[-j],
                    bws=bws$bw,
                    ukertype="liracine",
                    okertype="liracine")$ksum
        
        Wmat.sum <- npksum(exdat=X.eval[j,],
                           txdat=X.train[-j,],
                           bws=bws$bw,
                           ukertype="liracine",
                           okertype="liracine")$ksum
      } else {

        K <- npksum(exdat=X.eval[j,],
                    txdat=X.train[-j,],
                    weights=W[-j,],
                    tydat=y[-j],
                    bws=bws$bw,
                    ukertype="liracine",
                    okertype="liracine")$ksum
        
        Wmat.sum <- npksum(exdat=X.eval[j,],
                           txdat=X.train[-j,],
                           tydat=W[-j,],
                           weights=W[-j,],
                           bws=bws$bw,
                           ukertype="liracine",
                           okertype="liracine")$ksum[,,1]

      }
      
    }

    ## p == 0

    Wmat.sum <- as.matrix(Wmat.sum)

    nc <- ncol(Wmat.sum)

    if(tryCatch(Wmat.sum.inv <- as.matrix(solve(Wmat.sum)),
                error = function(e){
                  return(matrix(FALSE,nc,nc))
                })[1,1]!=FALSE) {
      
      ## No singularity problems...

      Aymat[j,] <- Wmat.sum.inv %*% K

    } else {
      
      ## Singularity problems...

      if(shrink==FALSE) {
        
        ## If we do not explicitly engage ridging then we do not fail
        ## and terminate, rather, we return NA when Wmat.sum is
        ## singular
        
        Aymat[j,] <- NA
        
      } else {

        ## Ridging - this code will only be hit for p >= 1 (no issues
        ## with local constant)

        epsilon <- 1/n.train
        ridge <- 0
        
        while(tryCatch(as.matrix(solve(Wmat.sum+diag(rep(ridge,nc)))),
                       error = function(e){
                         return(matrix(FALSE,nc,nc))
                       })[1,1]==FALSE) {
          ridge <- ridge + epsilon
        }

        Wmat.sum.inv <- as.matrix(solve(Wmat.sum+diag(rep(ridge,nc))))

        ## Add for debugging...

        warning(paste("Ridging obs. ", j, ", ridge = ", signif(ridge,6),sep=""),immediate.=warning.immediate,call.=!warning.immediate)

        ## Now compute the local constant mean, first, and second
        ## derivatives.  We need both loo and non-loo versions. Note
        ## here we reverse training and evaluation data so that we
        ## require only one call to npksum.

        if(loo == FALSE) {

          K.lc <- npksum(txdat=X.eval[j,],
                         exdat=X.train,
                         bws=bws$bw,
                         ukertype="liracine",
                         okertype="liracine")$ksum
          
          sM <- sum(y*K.lc)

        } else {
          
          K.lc <- npksum(txdat=X.eval[j,],
                         exdat=X.train[-j,],
                         bws=bws$bw,
                         ukertype="liracine",
                         okertype="liracine")$ksum
          
          sM <- sum(y[-j]*K.lc)

        }
        
        ## Ridge correction for the mean
        
        sK <- max(.Machine$double.eps,sum(K.lc))

        g.hat <- sM/sK
        
        K[1] <- K[1] + ridge * g.hat
        
        ## We only hit this code for p >= 1, so if singularity exists
        ## we will always shrink both the mean and first derivatives
        ## using local polynomial estimators.
        
        ## Ridge correction for derivatives... note that this presumes
        ## a second order gaussian kernel.
        
        for(m in 1:k) {
            
          h <- max(.Machine$double.eps,bws$bw[X.col.numeric][m])

          if(loo == FALSE) {
            
            Z <- (as.data.frame(X.train[,X.col.numeric])[,m]-as.data.frame(X.eval[j,X.col.numeric])[,m])/h
            sM1 <- sum(y*K.lc*Z)/h
            
          } else {
            
            Z <- (as.data.frame(X.train[-j,X.col.numeric])[,m]-as.data.frame(X.eval[j,X.col.numeric])[,m])/h
            sM1 <- sum(y[-j]*K.lc*Z)/h
            
          }
          
          sK1 <- sum(K.lc*Z)/h
          
          fp.hat <- sM1/sK-g.hat*sK1/sK
          
          K[1+m] <- K[1+m] + ridge * fp.hat
          
          if(p >= 2) {
            
            sK2 <- sum(K.lc*(Z^2-1))/(h^2)
            
            if(loo == FALSE) {
              
              sM2 <- sum(y*K.lc*(Z^2-1))/(h^2)
              
            } else {
              
              sM2 <- sum(y[-j]*K.lc*(Z^2-1))/(h^2)
              
            }
            
            sp.hat <- sM2/sK - sM1/sK*sK1/sK -
              fp.hat*sK1/sK - g.hat*(sK2/sK-(sK1/sK)^2)
            
            K[1+k+m] <- K[1+k+m] + ridge * sp.hat
            
          }
          
        }
        
      }
      
      Aymat[j,] <- Wmat.sum.inv %*% K
      
    }

  }

  return(data.frame(Aymat))

}

lscv <- function(mydata.train,
                 p=0,
                 shrink=TRUE,...) {

  ## Basic error checking...

  if(p < 0)
    stop(paste("Error: p (order of polynomial) must be a non-negative integer\np is (", p, ")\n",sep=""))

  ## mydata.train will always have at least one regressor, no need to
  ## cast as data.frame
  
  num.bw <- ncol(mydata.train)-1

  ## Which variables are categorical, which are discrete? Presume y is
  ## in column 1.

  mydata.train.numeric <- sapply(1:ncol(mydata.train),function(i){is.numeric(mydata.train[,i])})

  ## First initialize initial search values of the vector of
  ## bandwidths to lie in [0,1]
  
  init.search.vals <- runif(ncol(as.data.frame(mydata.train[,-1])))

  ## Next, figure out which are of type numeric and use initial values
  ## that lie in a draw from [.5, 1.5] times \sigma n^{-1/(4+k)}

  num.numeric <- ncol(mydata.train[,mydata.train.numeric])-1

  for(i in 2:ncol(mydata.train)) {
    if(mydata.train.numeric[i]==TRUE) {
      init.search.vals[i-1] <- runif(1,.5,1.5)*(IQR(mydata.train[,i])/1.349)*nrow(mydata.train)^{-1/(4+num.numeric)}
    }
  }

  ## We set na.rm=TRUE to trap NAs in mean() when shrinking is not
  ## used and singularities are encountered.

  write(c("cv",paste(rep("x",num.bw),seq(1:num.bw),sep="")),file="optim.out",ncol=(num.bw+1))

  sum.lscv <- function(bw.gamma,...) {

    ## Note - we set the kernel for unordered and ordered regressors
    ## to the liracine kernel (0<=lambda<=1) and test for proper
    ## bounds in sum.lscv.

    if(all(bw.gamma>=0)&&all(bw.gamma[!mydata.train.numeric[-1]]<=1)) {
      lscv <- mean((mydata.train[,1]-lpreg(mydata.train=mydata.train,bws=bw.gamma,p=p,loo=TRUE,shrink=shrink)[,1])^2,na.rm=TRUE)
    } else {
      lscv <- .Machine$double.xmax
    }

    write(c(lscv,bw.gamma),file="optim.out",ncol=(num.bw+1),append=TRUE)
    return(lscv)
  }

  par <- optim(init.search.vals,sum.lscv)$par

  return(list(par=par))

}

## $Id: cons_lib.R,v 1.5 2009/01/23 18:48:21 jracine Exp jracine $

## These functions return the weight matrix for a local constant mean,
## analytical first derivative, and analytical second derivative. The
## function supports mixed data types. It presumes that Y is in column
## 1. Basic error checking is undertaken. All partials are wrt the
## continuous regressors only. j.reg refers to the continuous
## regressors, and addresses each in order of appearance in the data
## objects mydata.train and mydata.eval.

Aymat.lc <- function(j.reg=0,
                     mydata.train=NULL,
                     mydata.eval=NULL,
                     bws=NULL) {

  ## Basic error checking...

  if(is.null(mydata.train)) stop("You must provide training data")
  if(is.null(mydata.eval)) mydata.eval <- mydata.train
  if(is.null(bws)) stop("You must provide a bandwidth object")

  y <- mydata.train[,1]

  n.train=nrow(mydata.train)
  n.eval=nrow(mydata.eval)

  X.train <- as.data.frame(mydata.train[,-1])
  names(X.train) <- names(mydata.train)[-1]

  ## Check whether it appears that X.eval has no y in column 1...

  if(ncol(mydata.eval)==(ncol(mydata.train)-1)) {
    X.eval <- as.data.frame(mydata.eval)
    names(X.eval) <- names(mydata.eval)
  } else {
    X.eval <- as.data.frame(mydata.eval[,-1])
    names(X.eval) <- names(mydata.eval)[-1]
  }

  ## Check whether it appears that training and evaluation data are
  ## conformable...

  if(ncol(X.train)!=ncol(X.eval))
    stop("Error: training and evaluation data have unequal number of columns\n")

  X.col.numeric <- sapply(1:ncol(X.train),function(i){is.numeric(X.train[,i])})

  ## k represents the number of numeric regressors, this will return
  ## zero if there are none

  k <- ncol(as.data.frame(X.train[,X.col.numeric]))

  if(j.reg<0||j.reg>2*k)
    stop(paste("Error: j.reg (integer) is invalid\n[min = ", 0, ", max = ", 2*k, "]\n",sep=""))

  Aymat <- matrix(NA,nrow=n.eval,ncol=n.train)

  for(j in 1:n.eval) {

    ## To get vector of kernel weights (as opposed to the kernel sum) we
    ## simply reverse the role of the training and evaluation data in
    ## npksum()
    
    K.vector <- npksum(txdat=X.eval[j,],
                       exdat=X.train,
                       bws=bws$bw,
                       ukertype="liracine",
                       okertype="liracine")$ksum

    ## Mean
    
    if(j.reg == 0) {

      ## Local constant mean weights, trap divide by zero

      Aymat[j,] <- y*K.vector/max(.Machine$double.eps,sum(K.vector))

    }

    ## First partials

    if(j.reg >= 1 && j.reg <= k) {

      sK <- max(.Machine$double.eps,sum(K.vector))
      
      ## First partials, trap divide by zero
    
      h <- max(.Machine$double.eps,bws$bw[X.col.numeric][j.reg])
      Z <- (as.data.frame(X.train[,X.col.numeric])[,j.reg]-as.data.frame(X.eval[j,X.col.numeric])[,j.reg])/h
      
      Aymat[j,] <- y*K.vector*(Z/(h*sK)-sum(K.vector*Z)/(h*sK^2))

    }

    ## Second partials

    if(j.reg > k && j.reg <= 2*k) {

      ## Mean, trap divide by zero

      M.vector <- y*K.vector
      sK <- max(.Machine$double.eps,sum(K.vector))
      
      g.hat.weights <- M.vector/sK 
      
      ## First partials, trap divide by zero
      
      h <- max(.Machine$double.eps,bws$bw[X.col.numeric][j.reg-k])
      Z <- (as.data.frame(X.train[,X.col.numeric])[,j.reg-k]-as.data.frame(X.eval[j,X.col.numeric])[,j.reg-k])/h
      
      M.1.vector <- M.vector*Z/h
      K.1.vector <- K.vector*Z/h
      K.2.vector <- K.vector*(Z^2-1)/h^2
      
      sK1divsK <- sum(K.1.vector)/sK
      sK2divsK <- sum(K.2.vector)/sK
      
      fp.hat.weights <- M.1.vector/sK-
        g.hat.weights*sK1divsK
      
      ## Second partials
      
      M.2.vector <- M.vector*(Z^2-1)/(h^2)
      
      sp.hat.weights <- M.2.vector/sK -
        M.1.vector/sK*sK1divsK -
          fp.hat.weights*sK1divsK -
            g.hat.weights*(sK2divsK-sK1divsK^2)
      
      Aymat[j,] <- sp.hat.weights
      
    }

  }
  
  return(n.train*Aymat)
}

lcreg <- function(mydata.train=NULL,
                  mydata.eval=NULL,
                  bws=NULL,
                  loo=FALSE) {

  ## Basic error checking...

  if(is.null(mydata.train)) stop("You must provide training data")
  if(is.null(mydata.eval)) mydata.eval <- mydata.train
  if(is.null(bws)) stop("You must provide a bandwidth object")

  y <- mydata.train[,1]

  n.train=nrow(mydata.train)
  n.eval=nrow(mydata.eval)

  X.train <- as.data.frame(mydata.train[,-1])
  names(X.train) <- names(mydata.train)[-1]

  ## Check whether it appears that X.eval has no y in column 1...

  if(ncol(mydata.eval)==(ncol(mydata.train)-1)) {
    X.eval <- as.data.frame(mydata.eval)
    names(X.eval) <- names(mydata.eval)
  } else {
    X.eval <- as.data.frame(mydata.eval[,-1])
    names(X.eval) <- names(mydata.eval)[-1]
  }

  ## Check whether it appears that training and evaluation data are
  ## conformable...

  if(ncol(X.train)!=ncol(X.eval))
    stop("Error: training and evaluation data have unequal number of columns\n")

  X.col.numeric <- sapply(1:ncol(X.train),function(i){is.numeric(X.train[,i])})

  ## k represents the number of numeric regressors, this will return
  ## zero if there are none

  k <- ncol(as.data.frame(X.train[,X.col.numeric]))

  Aymat <- matrix(NA,nrow=n.eval,ncol=(2*k+1))

  for(j in 1:n.eval) {

    if(loo == FALSE) {

      K.vector <- npksum(txdat=X.eval[j,],
                         exdat=X.train,
                         bws=bws$bw,
                         ukertype="liracine",
                         okertype="liracine")$ksum
      
      ## Mean
      
      M.vector <- y*K.vector
      g.hat <- sum(M.vector)/sum(K.vector)
      Aymat[j,1] <- g.hat <- sum(M.vector)/sum(K.vector)

      ## First and second partials
      
      for(m in 1:k) {
        
        h <- max(.Machine$double.eps,bws$bw[X.col.numeric][m])
        Z <- (as.data.frame(X.train[,X.col.numeric])[,m]-as.data.frame(X.eval[j,X.col.numeric])[,m])/h
        
        K.1.vector <- K.vector*Z/h
        K.2.vector <- K.vector*(Z^2-1)/(h^2)
        
        M.1.vector <- y*K.vector*Z/h
        M.2.vector <- y*K.vector*(Z^2-1)/(h^2)
        
        fp.hat <- sum(M.1.vector)/sum(K.vector)-g.hat*sum(K.1.vector)/sum(K.vector)
        sp.hat <- sum(M.2.vector)/sum(K.vector) -
          sum(M.1.vector)/sum(K.vector)*sum(K.1.vector)/sum(K.vector) -
            fp.hat*sum(K.1.vector)/sum(K.vector) -
              g.hat*(sum(K.2.vector)/sum(K.vector)-(sum(K.1.vector)/sum(K.vector))^2)
        
        Aymat[j,m+1] <- fp.hat
        Aymat[j,m+k+1] <- sp.hat

      }

    } else {

      ## Leave-one-out
    

      K.vector <- npksum(txdat=X.eval[j,],
                         exdat=X.train[-j,],
                         bws=bws$bw,
                         ukertype="liracine",
                         okertype="liracine")$ksum
      
      ## Mean
      
      M.vector <- y[-j]*K.vector
      g.hat <- sum(M.vector)/sum(K.vector)
      Aymat[j,1] <- g.hat <- sum(M.vector)/sum(K.vector)

      ## First and second partials
      
      for(m in 2:k) {
        
        h <- max(.Machine$double.eps,bws$bw[X.col.numeric][m])
        Z <- (as.data.frame(X.train[,X.col.numeric])[,m]-as.data.frame(X.eval[j,X.col.numeric])[,m])/h
        
        K.1.vector <- K.vector*Z/h
        K.2.vector <- K.vector*(Z^2-1)/(h^2)
        
        M.1.vector <- y[-j]*K.vector*Z/h
        M.2.vector <- y[-j]*K.vector*(Z^2-1)/(h^2)
        
        fp.hat <- sum(M.1.vector)/sum(K.vector)-g.hat*sum(K.1.vector)/sum(K.vector)
        sp.hat <- sum(M.2.vector)/sum(K.vector) -
          sum(M.1.vector)/sum(K.vector)*sum(K.1.vector)/sum(K.vector) -
            fp.hat*sum(K.1.vector)/sum(K.vector) -
              g.hat*(sum(K.2.vector)/sum(K.vector)-(sum(K.1.vector)/sum(K.vector))^2)
        
        Aymat[j,m+1] <- fp.hat
        Aymat[j,m+k+1] <- sp.hat
        
      }

    }

  }

  return(data.frame(Aymat))

}
