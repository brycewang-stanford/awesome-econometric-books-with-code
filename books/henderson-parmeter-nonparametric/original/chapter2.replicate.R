## Code to replicate the examples in Chapter 2 - univariate density estimation
## See the relevant source code in the file "chapter2.code.R"

	rm(list=ls())
	set.seed(123456)

	## Libraries
	library(stats)	
	library(memisc)
	library(minqa)
	library(graphics)

	## default kernel choice (epanechnikov, biweight, triweight, gaussian)
	kernel = "gaussian"
  
	## Calling the sourse code for Chapter 7
	source("sourcecode/chapter2.code.R")

	## Data
	dat <- read.csv("data/hp.data.csv", header=TRUE)
  	dat <- subset(dat, complete.cases(dat))
	attach(dat)

	## Output per worker - divided by average y/l over all time periods
	y <- y/l
  	y <- y/mean(y)

	## Yearly observations
	y.1960 <- as.vector(subset(y,year==1960))
	y.1975 <- as.vector(subset(y,year==1975))
	y.1990 <- as.vector(subset(y,year==1990))
	y.2005 <- as.vector(subset(y,year==2005))
  
  	## sorting the data to make it easier later
  	y.1960 <- sort(y.1960)
  	y.1975 <- sort(y.1975)
  	y.1990 <- sort(y.1990)
 	y.2005 <- sort(y.2005)

	## "estimating" histograms
	hist20.y.1960 <- hist(y.1960,breaks=20,xlab="1960",main="")
	hist20.y.1975 <- hist(y.1975,breaks=20,xlab="1975",main="")
	hist20.y.1990 <- hist(y.1990,breaks=20,xlab="1990",main="")
	hist20.y.2005 <- hist(y.2005,breaks=20,xlab="2005",main="")

	hist50.y.1960 <- hist(y.1960,breaks=50,xlab="1960",main="")
	hist50.y.1975 <- hist(y.1975,breaks=50,xlab="1975",main="")
	hist50.y.1990 <- hist(y.1990,breaks=50,xlab="1990",main="")
	hist50.y.2005 <- hist(y.2005,breaks=50,xlab="2005",main="")  

  	## rot bandwidths
	## all kernels
  	y.1960.ep.rot <- kdensity(y.1960,kernel="epanechnikov")$est.den
	y.1960.bi.rot <- kdensity(y.1960,kernel="biweight")$est.den
	y.1960.tri.rot <- kdensity(y.1960,kernel="triweight")$est.den
	y.1960.gau.rot <- kdensity(y.1960,kernel="gaussian")$est.den

  	y.1975.ep.rot <- kdensity(y.1975,kernel="epanechnikov")$est.den
	y.1975.bi.rot <- kdensity(y.1975,kernel="biweight")$est.den
	y.1975.tri.rot <- kdensity(y.1975,kernel="triweight")$est.den
	y.1975.gau.rot <- kdensity(y.1975,kernel="gaussian")$est.den

  	y.1990.ep.rot <- kdensity(y.1990,kernel="epanechnikov")$est.den
	y.1990.bi.rot <- kdensity(y.1990,kernel="biweight")$est.den
	y.1990.tri.rot <- kdensity(y.1990,kernel="triweight")$est.den
	y.1990.gau.rot <- kdensity(y.1990,kernel="gaussian")$est.den

  	y.2005.ep.rot <- kdensity(y.2005,kernel="epanechnikov")$est.den
	y.2005.bi.rot <- kdensity(y.2005,kernel="biweight")$est.den
	y.2005.tri.rot <- kdensity(y.2005,kernel="triweight")$est.den
	y.2005.gau.rot <- kdensity(y.2005,kernel="gaussian")$est.den

	## lcv
	## epanechnikov
	y.1960.ep.lcv <- kdensity(y.1960,kernel="epanechnikov")$bw
	y.1975.ep.lcv <- kdensity(y.1975,kernel="epanechnikov")$bw
	y.1990.ep.lcv <- kdensity(y.1990,kernel="epanechnikov")$bw
	y.2005.ep.lcv <- kdensity(y.2005,kernel="epanechnikov")$bw

	## Finding the max for the lcv function (note that the procedure has a minus in it)
	lower <- 0
	upper <- 5*sd(y.1960)
	y.1960.ep.lcv <- bobyqa(y.1960.ep.lcv,lcv,lower=lower,upper=upper,x=y.1960,kernel="epanechnikov")$par
	y.1960.ep.lcv <- kdensity(y.1960,bw=y.1960.ep.lcv,kernel="epanechnikov")$est.den

	upper <- 5*sd(y.1975)
	y.1975.ep.lcv <- bobyqa(y.1975.ep.lcv,lcv,lower=lower,upper=upper,x=y.1975,kernel="epanechnikov")$par
	y.1975.ep.lcv <- kdensity(y.1975,bw=y.1975.ep.lcv,kernel="epanechnikov")$est.den

	upper <- 5*sd(y.1990)
	y.1990.ep.lcv <- bobyqa(y.1990.ep.lcv,lcv,lower=lower,upper=upper,x=y.1990,kernel="epanechnikov")$par
	y.1990.ep.lcv <- kdensity(y.1990,bw=y.1990.ep.lcv,kernel="epanechnikov")$est.den

	upper <- 5*sd(y.2005)
	y.2005.ep.lcv <- bobyqa(y.2005.ep.lcv,lcv,lower=lower,upper=upper,x=y.2005,kernel="epanechnikov")$par
	y.2005.ep.lcv <- kdensity(y.2005,bw=y.2005.ep.lcv,kernel="epanechnikov")$est.den

	## gaussian
	y.1960.gau.lcv <- kdensity(y.1960,kernel="gaussian")$bw
	y.1975.gau.lcv <- kdensity(y.1975,kernel="gaussian")$bw
	y.1990.gau.lcv <- kdensity(y.1990,kernel="gaussian")$bw
	y.2005.gau.lcv <- kdensity(y.2005,kernel="gaussian")$bw

	upper <- 5*sd(y.1960)
	y.1960.gau.lcv <- bobyqa(y.1960.gau.lcv,lcv,lower=lower,upper=upper,x=y.1960,kernel="gaussian")$par
	y.1960.gau.lcv <- kdensity(y.1960,bw=y.1960.gau.lcv,kernel="gaussian")$est.den

	upper <- 5*sd(y.1975)
	y.1975.gau.lcv <- bobyqa(y.1975.gau.lcv,lcv,lower=lower,upper=upper,x=y.1975,kernel="gaussian")$par
	y.1975.gau.lcv <- kdensity(y.1975,bw=y.1975.gau.lcv,kernel="gaussian")$est.den

	upper <- 5*sd(y.1990)
	y.1990.gau.lcv <- bobyqa(y.1990.gau.lcv,lcv,lower=lower,upper=upper,x=y.1990,kernel="gaussian")$par
	y.1990.gau.lcv <- kdensity(y.1990,bw=y.1990.gau.lcv,kernel="gaussian")$est.den

	upper <- 5*sd(y.2005)
	y.2005.gau.lcv <- bobyqa(y.2005.gau.lcv,lcv,lower=lower,upper=upper,x=y.2005,kernel="gaussian")$par
	y.2005.gau.lcv <- kdensity(y.2005,bw=y.2005.gau.lcv,kernel="gaussian")$est.den

	## lscv
	## epanechnikov
	y.1960.ep.lscv <- kdensity(y.1960,kernel="epanechnikov")$bw
	y.1975.ep.lscv <- kdensity(y.1975,kernel="epanechnikov")$bw
	y.1990.ep.lscv <- kdensity(y.1990,kernel="epanechnikov")$bw
	y.2005.ep.lscv <- kdensity(y.2005,kernel="epanechnikov")$bw

	## Finding the min for the lscv function
	lower <- 0
	upper <- 5*sd(y.1960)
	y.1960.ep.lscv <- bobyqa(y.1960.ep.lscv,lscv,lower=lower,upper=upper,x=y.1960,kernel="epanechnikov")$par
	y.1960.ep.lscv <- kdensity(y.1960,bw=y.1960.ep.lscv,kernel="epanechnikov")$est.den

	upper <- 5*sd(y.1975)
	y.1975.ep.lscv <- bobyqa(y.1975.ep.lscv,lscv,lower=lower,upper=upper,x=y.1975,kernel="epanechnikov")$par
	y.1975.ep.lscv <- kdensity(y.1975,bw=y.1975.ep.lscv,kernel="epanechnikov")$est.den

	upper <- 5*sd(y.1990)
	y.1990.ep.lscv <- bobyqa(y.1990.ep.lscv,lscv,lower=lower,upper=upper,x=y.1990,kernel="epanechnikov")$par
	y.1990.ep.lscv <- kdensity(y.1990,bw=y.1990.ep.lscv,kernel="epanechnikov")$est.den

	upper <- 5*sd(y.2005)
	y.2005.ep.lscv <- bobyqa(y.2005.ep.lscv,lscv,lower=lower,upper=upper,x=y.2005,kernel="epanechnikov")$par
	y.2005.ep.lscv <- kdensity(y.2005,bw=y.2005.ep.lscv,kernel="epanechnikov")$est.den

	## gaussian
	y.1960.gau.lscv <- kdensity(y.1960,kernel="gaussian")$bw
	y.1975.gau.lscv <- kdensity(y.1975,kernel="gaussian")$bw
	y.1990.gau.lscv <- kdensity(y.1990,kernel="gaussian")$bw
	y.2005.gau.lscv <- kdensity(y.2005,kernel="gaussian")$bw

	upper <- 5*sd(y.1960)
	y.1960.gau.lscv <- bobyqa(y.1960.gau.lscv,lscv,lower=lower,upper=upper,x=y.1960,kernel="gaussian")$par
	y.1960.gau.lscv <- kdensity(y.1960,bw=y.1960.gau.lscv,kernel="gaussian")$est.den

	upper <- 5*sd(y.1975)
	y.1975.gau.lscv <- bobyqa(y.1975.gau.lscv,lscv,lower=lower,upper=upper,x=y.1975,kernel="gaussian")$par
	y.1975.gau.lscv <- kdensity(y.1975,bw=y.1975.gau.lscv,kernel="gaussian")$est.den

	upper <- 5*sd(y.1990)
	y.1990.gau.lscv <- bobyqa(y.1990.gau.lscv,lscv,lower=lower,upper=upper,x=y.1990,kernel="gaussian")$par
	y.1990.gau.lscv <- kdensity(y.1990,bw=y.1990.gau.lscv,kernel="gaussian")$est.den

	upper <- 5*sd(y.2005)
	y.2005.gau.lscv <- bobyqa(y.2005.gau.lscv,lscv,lower=lower,upper=upper,x=y.2005,kernel="gaussian")$par
	y.2005.gau.lscv <- kdensity(y.2005,bw=y.2005.gau.lscv,kernel="gaussian")$est.den

	## dpi
	y.1960.gau.dpi <- dpi(y.1960)
	y.1975.gau.dpi <- dpi(y.1975)
	y.1990.gau.dpi <- dpi(y.1990)
	y.2005.gau.dpi <- dpi(y.2005)

	y.1960.gau.dpi <- kdensity(y.1960,bw=y.1960.gau.dpi,kernel="gaussian")$est.den
	y.1975.gau.dpi <- kdensity(y.1975,bw=y.1975.gau.dpi,kernel="gaussian")$est.den
	y.1990.gau.dpi <- kdensity(y.1990,bw=y.1990.gau.dpi,kernel="gaussian")$est.den
	y.2005.gau.dpi <- kdensity(y.2005,bw=y.2005.gau.dpi,kernel="gaussian")$est.den

	## figures
	## histograms
	par(mfrow=c(2,2))
	hist(y.1960,breaks=20,xlab="Output per-worker (1960)",main="")
	hist(y.1975,breaks=20,xlab="Output per-worker (1975)",main="")
	hist(y.1990,breaks=20,xlab="Output per-worker (1990)",main="")
	hist(y.2005,breaks=20,xlab="Output per-worker (2005)",main="")

	dev.new()

	par(mfrow=c(2,2))
	hist(y.1960,breaks=50,xlab="Output per-worker (1960)",main="")
	hist(y.1975,breaks=50,xlab="Output per-worker (1975)",main="")
	hist(y.1990,breaks=50,xlab="Output per-worker (1990)",main="")
	hist(y.2005,breaks=50,xlab="Output per-worker (2005)",main="")

	dev.new()

	## rot
	## different kernel functions
	par(mfrow=c(2,2))
	plot(y.1960,y.1960.ep.rot,type="l",lwd=2,xlab="Output per-worker (1960)",ylab="Density")
	lines(y.1960,y.1960.bi.rot,lty=2,lwd=2)
	lines(y.1960,y.1960.tri.rot,lty=3,lwd=2)
	lines(y.1960,y.1960.gau.rot,lty=4,lwd=2)
	#legend(1.4,0.8,c("Epanechnikov","Biweight","Triweight","Gaussian"),col=1:4,lty=1:4,lwd=2)
	plot(y.1975,y.1975.ep.rot,type="l",lwd=2,xlab="Output per-worker (1975)",ylab="Density")
	lines(y.1975,y.1975.bi.rot,lty=2,lwd=2)
	lines(y.1975,y.1975.tri.rot,lty=3,lwd=2)
	lines(y.1975,y.1975.gau.rot,lty=4,lwd=2)
	plot(y.1990,y.1990.ep.rot,type="l",lwd=2,xlab="Output per-worker (1990)",ylab="Density")
	lines(y.1990,y.1990.bi.rot,lty=2,lwd=2)
	lines(y.1990,y.1990.tri.rot,lty=3,lwd=2)
	lines(y.1990,y.1990.gau.rot,lty=4,lwd=2)
	plot(y.2005,y.2005.ep.rot,type="l",lwd=2,xlab="Output per-worker (2005)",ylab="Density")
	lines(y.2005,y.2005.bi.rot,lty=2,lwd=2)
	lines(y.2005,y.2005.tri.rot,lty=3,lwd=2)
	lines(y.2005,y.2005.gau.rot,lty=4,lwd=2)

	dev.new()

	## different years for ep
	plot(y.1960,y.1960.ep.rot,type="l",lwd=2,
		xlab="Output per-worker",ylab="Density",
		xlim=c(0,5))
	lines(y.1975,y.1975.ep.rot,lty=2,lwd=2)
	lines(y.1990,y.1990.ep.rot,lty=3,lwd=2)
	lines(y.2005,y.2005.ep.rot,lty=4,lwd=2)
	legend(4,0.8,c("1960","1975","1990","2005"),col=1:4,lty=1:4,lwd=2)

	dev.new()

	## lcv and lscv
	par(mfrow=c(2,2))
	plot(y.1960,y.1960.ep.lscv,type="l",lwd=2,xlab="Output per-worker (1960)",ylab="Density")
	lines(y.1960,y.1960.ep.lcv,lty=2,lwd=2)
	lines(y.1960,y.1960.gau.lscv,lty=3,lwd=2)
	lines(y.1960,y.1960.gau.lcv,lty=4,lwd=2)
	legend("topright",c("Epanechnikov - LSCV","Epanechnikov - LCV","Gaussian - LSCV","Gaussian - LCV"),col=1:4,lty=1:4,lwd=2)
	plot(y.1975,y.1975.ep.lscv,type="l",lwd=2,xlab="Output per-worker (1975)",ylab="Density")
	lines(y.1975,y.1975.ep.lcv,lty=2,lwd=2)
	lines(y.1975,y.1975.gau.lscv,lty=3,lwd=2)
	lines(y.1975,y.1975.gau.lcv,lty=4,lwd=2)
	legend("topright",c("Epanechnikov - LSCV","Epanechnikov - LCV","Gaussian - LSCV","Gaussian - LCV"),col=1:4,lty=1:4,lwd=2)
	plot(y.1990,y.1990.ep.lscv,type="l",lwd=2,xlab="Output per-worker (1990)",ylab="Density")
	lines(y.1990,y.1990.ep.lcv,lty=2,lwd=2)
	lines(y.1990,y.1990.gau.lscv,lty=3,lwd=2)
	lines(y.1990,y.1990.gau.lcv,lty=4,lwd=2)
	legend("topright",c("Epanechnikov - LSCV","Epanechnikov - LCV","Gaussian - LSCV","Gaussian - LCV"),col=1:4,lty=1:4,lwd=2)
	plot(y.2005,y.2005.ep.lscv,type="l",lwd=2,xlab="Output per-worker (2005)",ylab="Density")
	lines(y.2005,y.2005.ep.lcv,lty=2,lwd=2)
	lines(y.2005,y.2005.gau.lscv,lty=3,lwd=2)
	lines(y.2005,y.2005.gau.lcv,lty=4,lwd=2)
	legend("topright",c("Epanechnikov - LSCV","Epanechnikov - LCV","Gaussian - LSCV","Gaussian - LCV"),col=1:4,lty=1:4,lwd=2)

	dev.new()

	## dpi
	plot(y.1960,y.1960.gau.dpi,type="l",lwd=2,
		xlab="Output per-worker",ylab="Density",
		xlim=c(0,5),ylim=c(0,0.6))
	lines(y.1975,y.1975.gau.dpi,lty=2,lwd=2)
	lines(y.1990,y.1990.gau.dpi,lty=3,lwd=2)
	lines(y.2005,y.2005.gau.dpi,lty=4,lwd=2)
	legend(4,0.55,c("1960","1975","1990","2005"),col=1:4,lty=1:4,lwd=2)

	dev.new()

	## 2005 plots for each type of estimation - gaussian kernels
	plot(y.2005,y.2005.gau.dpi,type="l",lwd=2,
		xlab="Output per-worker",ylab="Density",
		xlim=c(0,6),ylim=c(0,1))
	lines(y.2005,y.2005.gau.lscv,lty=2,lwd=2)
	lines(y.2005,y.2005.gau.lcv,lty=3,lwd=2)
	lines(y.2005,y.2005.gau.rot,lty=4,lwd=2)
	legend(4,0.8,c("DPI","LSCV","LCV","ROT"),col=1:4,lty=1:4,lwd=2)
	




















