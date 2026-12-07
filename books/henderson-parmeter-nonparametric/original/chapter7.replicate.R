## Code to replicate the examples in Chapter 7 - Discrete density
## See the relevant source code in the file "chapter7.code.R"

	rm(list=ls())
	set.seed(123456)

	## Libraries
	library(stats)		
	library(minqa)
	library(graphics)

	## Kernel choice (epanechnikov, biweight, triweight, gaussian)
	kernel = "gaussian"

	## Calling the sourse code for Chapter 7
	source("sourcecode/chapter7.code.R")

	## Data
	dat <- read.csv("data/hp.data.csv", header=TRUE)
   	dat <- subset(dat, complete.cases(dat))
  	attach(dat)

	## Per capita terms and then dividing by average to make easier to see
	y <- y/POP
	k <- k/POP
	h <- h/POP

	y <- as.matrix(y/mean(y))
	k <- as.matrix(k/mean(k))
	h <- as.matrix(h/mean(h))

	x <- data.frame(k,h,region,year)
	x.name <- dimnames(x)[[2]]

	yx <- as.matrix(cbind(y,x))

	## Data type - 0 (continious), 1 (unordered), 2 (ordered)
	data.type.x <- as.matrix(c(0,0,1,2))
	data.type.y <- 0

	data.type <- as.matrix(c(data.type.y,data.type.x))

	## Amount of each data type
	qc <- length(subset(data.type,data.type==0))
	qu <- length(subset(data.type,data.type==1))
	qo <- length(subset(data.type,data.type==2))

	## Dimensions of the data and other useful values
	n <- length(y)
	q <- qc + qu + qo

	B.se <- 399

	## Rule of Thumb for Initial bandwidths (normal reference)
	## Note that there is no theoretical foundation
	## Setting discrete bandwidths equal to 1/2
	bw.start <- as.matrix(rep(0.5,q))

	for (j in 1:q){

		if(data.type[j]==0){
			bw.start[j] <- 1.06*sd(yx[,j])*n^(-1/(4+qc))
		}

	}

	## generic multivariate density estimation
	fhat.yx <- kdensity(x=yx,data.type=data.type,bw=bw.start,loo=0)
	fhat.x <- kdensity(x=x,data.type=data.type.x,bw=bw.start[2:q],loo=0)
	fhat.y.x <- fhat.yx$est.den/fhat.x$est.den

	## defining OECD (actually just region 1 - most of the OECD nations)
	oecd <- ifelse(region==1,1,0)
	oecdays <- as.matrix(cbind(oecd,ays))

	####################################################################

	## Figures

	####################################################################
	
	bw.oecd <- 0.5
	bw.ays <- 1.06*sd(ays)*(n^(-.2))

	## Figure 7.4
	fhat.oecdays <- kdensity(x=oecdays,data.type=c(1,0),bw=c(bw.oecd,bw.ays))
	fhat.ays <- kdensity(x=ays,data.type=0,bw=bw.ays)
	fhat.oecd.ays <- fhat.oecdays$est.den/fhat.ays$est.den

	fhat.oecd.ays.ord <- cbind(ays,fhat.oecd.ays)[order(ays),] 
  
	fhat.two <- cbind(ays,fhat.oecd.ays,oecd)[order(ays),]
  	fhat.oecd.0 <- subset(fhat.two,fhat.two[,3]==0)
	fhat.oecd.1 <- subset(fhat.two,fhat.two[,3]==1)
	plot(fhat.oecd.0[,1],fhat.oecd.0[,2],type="l",lwd=2,col="black",lty=1,
	     xlab="Average years of schooling",ylab="f(OECD | Average years of schooling)",
           xlim=c(0,12.5),ylim=c(0.5,1.0))
  	lines(fhat.oecd.1[,1],fhat.oecd.1[,2],type="l",lwd=2,col="black",lty=2)
	legend(8.0,0.95,legend=c("non-OECD","OECD"),
	       lty=c(1,2),
	       lwd=rep(2,5),
	       col=c("black","black"))

	dev.new()
  
	## Figure 7.5
	## 0 1 weights for OECD (region 1)
	fhat.oecdays <- kdensity(x=oecdays,data.type=c(1,0),bw=c(0,bw.ays))
	fhat.oecd <- kdensity(x=oecd,data.type=1,bw=0)
	fhat.ays.oecd <- fhat.oecdays$est.den/fhat.oecd$est.den

	fhat.ays.oecd.ord <- cbind(ays,fhat.ays.oecd)[order(ays),]

	fhat.two <- cbind(ays,fhat.ays.oecd,oecd)[order(ays),]
  	fhat.oecd.0 <- subset(fhat.two,fhat.two[,3]==0)
	fhat.oecd.1 <- subset(fhat.two,fhat.two[,3]==1)
	plot(fhat.oecd.0[,1],fhat.oecd.0[,2],type="l",lwd=2,col="black",lty=1,
	     xlab="Average years of schooling",ylab="f(Average years of schooling | OECD)",
           xlim=c(0,12.5),ylim=c(0.0,0.20))
  	lines(fhat.oecd.1[,1],fhat.oecd.1[,2],type="l",lwd=2,col="black",lty=2)
	legend(8.90,0.20,legend=c("non-OECD","OECD"),
	       lty=c(1,2),
	       lwd=rep(2,5),
	       col=c("black","black"))

	dev.new()

	## Figure 7.6
	## 1/2 weights for OECD (region 1)
	fhat.oecd <- kdensity(x=oecd,data.type=1,bw=bw.oecd)
	fhat.ays.oecd <- fhat.oecdays$est.den/fhat.oecd$est.den

	fhat.ays.oecd.ord <- cbind(ays,fhat.ays.oecd)[order(ays),]

	fhat.two <- cbind(ays,fhat.ays.oecd,oecd)[order(ays),]
  	fhat.oecd.0 <- subset(fhat.two,fhat.two[,3]==0)
	fhat.oecd.1 <- subset(fhat.two,fhat.two[,3]==1)
	plot(fhat.oecd.0[,1],fhat.oecd.0[,2],type="l",lwd=2,col="black",lty=1,
	     xlab="Average years of schooling",ylab="f(Average years of schooling | OECD)",
           xlim=c(0,12.5),ylim=c(0.0,0.120))
  	lines(fhat.oecd.1[,1],fhat.oecd.1[,2],type="l",lwd=2,col="black",lty=2)
	legend(8.90,0.110,legend=c("non-OECD","OECD"),
	       lty=c(1,2),
	       lwd=rep(2,5),
	       col=c("black","black"))

	dev.new() 

	## Figure 7.7
	## uniform weights for OECD (region 1)
	fhat.oecdays <- kdensity(x=oecdays,data.type=c(1,0),bw=c(1,bw.ays))
	fhat.oecd <- kdensity(x=oecd,data.type=1,bw=1)
	fhat.ays.oecd <- fhat.oecdays$est.den/fhat.oecd$est.den

	fhat.ays.oecd.ord <- cbind(ays,fhat.ays.oecd)[order(ays),]

	fhat.two <- cbind(ays,fhat.ays.oecd,oecd)[order(ays),]
  	fhat.oecd.0 <- subset(fhat.two,fhat.two[,3]==0)
	fhat.oecd.1 <- subset(fhat.two,fhat.two[,3]==1)
	plot(fhat.oecd.0[,1],fhat.oecd.0[,2],type="l",lwd=2,col="black",lty=1,
	     xlab="Average years of schooling",ylab="f(Average years of schooling | OECD)",
           xlim=c(0,12.5),ylim=c(0.0,0.120))
  	lines(fhat.oecd.1[,1],fhat.oecd.1[,2],type="l",lwd=2,col="black",lty=2)
	legend(8.90,0.110,legend=c("non-OECD","OECD"),
	       lty=c(1,2),
	       lwd=rep(2,5),
	       col=c("black","black"))



