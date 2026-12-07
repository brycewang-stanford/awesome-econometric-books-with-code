## Code to replicate the examples in Chapter 3 - multivariate density estimation
## See the relevant source code in the file "chapter3.code.R"

	rm(list=ls())
	set.seed(123456)

	## Libraries
	library(stats)	
	library(memisc)
	library(minqa)
	library(graphics)
	library(np)

	## default kernel choice (epanechnikov, biweight, triweight, gaussian)
	kernel = "gaussian"
  
	## Calling the sourse code for Chapter 3 (currently using np package, but will try to fix replace this soon)
	source("sourcecode/chapter3.code.R")

	## Data
	data <- read.csv("data/hp.data.csv", header=TRUE)
  	data <- subset(data, complete.cases(data))
	attach(data)

	dd.1960 <- data.frame(subset(data,year==1960))[,c(4,5,8,12)]
	names(dd.1960) <- c("pop","y","k","h")

	newdata <- data.frame(y=dd.1960$y/dd.1960$pop,k=dd.1960$k/dd.1960$pop,h=dd.1960$h/dd.1960$pop)

	dd.1960 <- newdata

	# dd.1960 <- apply(dd.1960,2,function(z)z/median(z))
	# dd.1960 <- apply(dd.1960,2,function(z)z/IQR(z))
	dd.1960 <- apply(dd.1960,2,function(z)(z-mean(z))/sd(z))

	dd.1960 <- data.frame(dd.1960)

	k.eval <- seq(quantile(dd.1960[,2],prob=0.05)-3,quantile(dd.1960[,2],prob=1)+1,length=25)
	h.eval <- seq(quantile(dd.1960[,3],prob=0.05)-3,quantile(dd.1960[,3],prob=1)+1,length=25)

	k.eval <- seq(-3,3,length=25)
	h.eval <- seq(-3,3,length=25)

	dd.1960.eval <- expand.grid(k=k.eval,h=h.eval)

	## Now estimate bivariate density
	bw.1960 <- npudensbw(formula=~k+h,bwmethod="normal-reference",data=dd.1960)
	bw.1960 <- npudensbw(formula=~k+h,bwmethod="cv.ml",data=dd.1960)

	# bw.1960$bw <- bandwidths.ROT.bi[3,1:2]

	fhat.1960 <- fitted(npudens(bws=bw.1960,data=dd.1960,newdata=dd.1960.eval))

	f.1960 <- matrix(fhat.1960,length(k.eval),length(h.eval))

	persp(k.eval,h.eval,f.1960,col="gray",
		ylab="Human Capital",xlab="Physical Capital",zlab="Density",
		theta=40,phi=50,main="Bivariate Density (1960)",
		ticktype="detailed")
	dev.new()

	contour(k.eval,h.eval,f.1960,
			xlab="Physical Capital",
			ylab="Human Capital",
			main="1960 Contour Plot")
	dev.new()

	## Now plot using a bivariate normal
	library(mvtnorm)

	mu <- c(0,0)
	sigma <- matrix(c(1,rep(cov(dd.1960$k,dd.1960$h),2),1),2,2)

	fhat.1960.norm <- dmvnorm(dd.1960.eval,mean=mu,sigma=sigma)

	f.1960.norm <- matrix(fhat.1960.norm,length(k.eval),length(h.eval))

	persp(k.eval,h.eval,f.1960.norm,col="gray",
		ylab="Human Capital",xlab="Physical Capital",zlab="Density",
		theta=40,phi=50,main="Bivariate Normal Density (1960)",
		ticktype="detailed")
	dev.new()

	
	contour(k.eval,h.eval,f.1960.norm,
		xlab="Physical Capital",
		ylab="Human Capital",
		main="1960 Contour Plot (Bivariate Normal)")
	dev.new()

	dd.2000 <- data.frame(subset(data,year==2000))[,c(4,5,8,12)]
	names(dd.2000) <- c("pop","y","k","h")

	newdata <- data.frame(y=dd.2000$y/dd.2000$pop,k=dd.2000$k/dd.2000$pop,h=dd.2000$h/dd.2000$pop)

	dd.2000 <- newdata

	# dd.2000 <- apply(dd.2000,2,function(z)z/median(z))
	# dd.2000 <- apply(dd.2000,2,function(z)z/IQR(z))
	dd.2000 <- apply(dd.2000,2,function(z)(z-mean(z))/sd(z))

	dd.2000 <- data.frame(dd.2000)

	k.eval <- seq(quantile(dd.2000[,2],prob=0.05)-3,quantile(dd.2000[,2],prob=1)+1,length=25)
	h.eval <- seq(quantile(dd.2000[,3],prob=0.05)-3,quantile(dd.2000[,3],prob=1)+1,length=25)

	k.eval <- seq(-3,3,length=25)
	h.eval <- seq(-3,3,length=25)

	dd.2000.eval <- expand.grid(k=k.eval,h=h.eval)

	## Now estimate bivariate density
	bw.2000 <- npudensbw(formula=~k+h,bwmethod="normal-reference",data=dd.2000)
	bw.2000 <- npudensbw(formula=~k+h,bwmethod="cv.ml",data=dd.2000)

	# bw.2000$bw <- bandwidths.ROT.bi[3,1:2]

	fhat.2000 <- fitted(npudens(bws=bw.2000,data=dd.2000,newdata=dd.2000.eval))

	f.2000 <- matrix(fhat.2000,length(k.eval),length(h.eval))

	persp(k.eval,h.eval,f.2000,col="gray",
		ylab="Human Capital",xlab="Physical Capital",zlab="Density",
		theta=40,phi=50,main="Bivariate Density (2000)",
		ticktype="detailed")
	dev.new()

	
	contour(k.eval,h.eval,f.2000,
			xlab="Physical Capital",
			ylab="Human Capital",
			main="2000 Contour Plot")
	dev.new()

	## Now plot using a bivariate normal
	library(mvtnorm)

	mu <- c(0,0)
	sigma <- matrix(c(1,rep(cov(dd.2000$k,dd.2000$h),2),1),2,2)

	fhat.2000.norm <- dmvnorm(dd.2000.eval,mean=mu,sigma=sigma)

	f.2000.norm <- matrix(fhat.2000.norm,length(k.eval),length(h.eval))

	persp(k.eval,h.eval,f.2000.norm,col="gray",
		ylab="Human Capital",xlab="Physical Capital",zlab="Density",
		theta=40,phi=50,main="Bivariate Normal Density (2000)",
		ticktype="detailed")
	dev.new()

	contour(k.eval,h.eval,f.2000.norm,
		xlab="Physical Capital",
		ylab="Human Capital",
		main="2000 Contour Plot (Bivariate Normal)")
	dev.new()


	## Now the conditional densities
	dd.1960 <- data.frame(subset(data,year==1960))[,c(4,5,8,12)]
	names(dd.1960) <- c("pop","y","k","h")

	newdata <- data.frame(y=dd.1960$y/dd.1960$pop,k=dd.1960$k/dd.1960$pop,h=dd.1960$h/dd.1960$pop)

	dd.1960 <- newdata

	bw.1960.c <- npcdensbw(formula=y~k+h,bwmethod="cv.ml",data=dd.1960)

	y.eval <- seq(min(dd.1960$y),max(dd.1960$y),length=100)

	k.eval25 <- quantile(dd.1960$k,prob=0.25)
	h.eval25 <- quantile(dd.1960$h,prob=0.25)

	k.eval50 <- quantile(dd.1960$k,prob=0.5)
	h.eval50 <- quantile(dd.1960$h,prob=0.5)

	k.eval75 <- quantile(dd.1960$k,prob=0.75)
	h.eval75 <- quantile(dd.1960$h,prob=0.75)

	data.eval25 <- expand.grid(y=y.eval,k=k.eval25,h=h.eval25)
	data.eval50 <- expand.grid(y=y.eval,k=k.eval50,h=h.eval50)
	data.eval75 <- expand.grid(y=y.eval,k=k.eval75,h=h.eval75)

	fhat.1960.c25 <- fitted(npcdens(bws=bw.1960.c,data=dd.1960,newdata=data.eval25))
	fhat.1960.c50 <- fitted(npcdens(bws=bw.1960.c,data=dd.1960,newdata=data.eval50))
	fhat.1960.c75 <- fitted(npcdens(bws=bw.1960.c,data=dd.1960,newdata=data.eval75))

	## Plot out conditional densities
	plot(y.eval,fhat.1960.c25,type="l",lwd=2,lty=1,col="black",
		xlab="Per Capita Output",ylab="Density")
	lines(y.eval,fhat.1960.c50,lwd=2,lty=2,col="blue")
	lines(y.eval,fhat.1960.c75,lwd=2,lty=3,col="red")
	legend(10770,0.00034,legend=c("25th","50th","75th"),
		lty=c(1:3),col=c("black","blue","red"),
		lwd=rep(2,3))
	dev.new()

	## And 2000
	dd.2000 <- data.frame(subset(data,year==2000))[,c(4,5,8,12)]
	names(dd.2000) <- c("pop","y","k","h")

	newdata <- data.frame(y=dd.2000$y/dd.2000$pop,k=dd.2000$k/dd.2000$pop,h=dd.2000$h/dd.2000$pop)

	dd.2000 <- newdata

	bw.2000.c <- npcdensbw(formula=y~k+h,bwmethod="cv.ml",data=dd.2000)

	y.eval <- seq(min(dd.2000$y),max(dd.2000$y),length=100)

	k.eval25 <- quantile(dd.2000$k,prob=0.25)
	h.eval25 <- quantile(dd.2000$h,prob=0.25)

	k.eval50 <- quantile(dd.2000$k,prob=0.5)
	h.eval50 <- quantile(dd.2000$h,prob=0.5)

	k.eval75 <- quantile(dd.2000$k,prob=0.75)
	h.eval75 <- quantile(dd.2000$h,prob=0.75)

	data.eval25 <- expand.grid(y=y.eval,k=k.eval25,h=h.eval25)
	data.eval50 <- expand.grid(y=y.eval,k=k.eval50,h=h.eval50)
	data.eval75 <- expand.grid(y=y.eval,k=k.eval75,h=h.eval75)

	fhat.2000.c25 <- fitted(npcdens(bws=bw.2000.c,data=dd.2000,newdata=data.eval25))
	fhat.2000.c50 <- fitted(npcdens(bws=bw.2000.c,data=dd.2000,newdata=data.eval50))
	fhat.2000.c75 <- fitted(npcdens(bws=bw.2000.c,data=dd.2000,newdata=data.eval75))

	## Plot out conditional densities
	plot(y.eval,fhat.2000.c25,type="l",lwd=2,lty=1,col="black",
		xlab="Per Capita Output",ylab="Density")
	lines(y.eval,fhat.2000.c50,lwd=2,lty=2,col="blue")
	lines(y.eval,fhat.2000.c75,lwd=2,lty=3,col="red")
	legend(39125.71,0.00011,legend=c("25th","50th","75th"),
		lty=c(1:3),col=c("black","blue","red"),
		lwd=rep(2,3))









