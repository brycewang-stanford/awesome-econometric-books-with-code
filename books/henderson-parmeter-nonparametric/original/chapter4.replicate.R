## Code to replicate the examples in Chapter 4 - Density Testing
## See the relevant source code in the file "chapter4.code.R"

	rm(list=ls())
	set.seed(123456)

	## Libraries
	library(stats)		
	library(memisc)
	library(minqa)
	library(graphics)
	library(micEconCES)

	## Kernel choice (epanechnikov, biweight, triweight, gaussian)
	kernel = "gaussian"

	## Calling the source code for Chapter 5
	source("sourcecode/chapter4.code.R")
	source("sourcecode/bump.R")

	## Data
	dat <- read.csv("data/hp.data.csv", header=TRUE)
   	dat <- subset(dat, complete.cases(dat))
  	attach(dat)

	## Just the human capital component
	h <- h/l

	ykh <- cbind(y,k,h)
	data.name <- dimnames(ykh)[[2]]

	## Output, capital and human capital per worker
	y <- y/l
	k <- k/l
	h <- h/l

	## Yearly observations
	y.1960 <- subset(y,year==1960)
	y.1975 <- subset(y,year==1975)
	y.1990 <- subset(y,year==1990)
	y.2005 <- subset(y,year==2005)

	k.2005 <- subset(k,year==2005)
	h.2005 <- subset(h,year==2005)

	## Grouping observations by region - OECD vs non-OECD
	y.oecd <- subset(y,region==1)
	y.nonoecd <- subset(y,region!=1)

	n <- length(y)
	ones <- rep(1,n)

	B.se <- 999

	#######################################################################

	## Tests

	#######################################################################

	## Equality
	li.test.y1960y2005 <- li.test(x=y.1960,y=y.2005,bw.x=NULL,bw.y=NULL,nb=B.se)
	li.test.oecdnonoecd <-li.test(x=y.oecd,y=y.nonoecd,bw.x=NULL,bw.y=NULL,nb=B.se)

	## Correct parametric specification - Gaussian
	fan.test.y2005 <- fan.test(x=y.2005,bw=NULL,nb=B.se)
	fan.test.k2005 <- fan.test(x=k.2005,bw=NULL,nb=B.se)
	fan.test.h2005 <- fan.test(x=h.2005,bw=NULL,nb=B.se)

	## Test for independence
	ind.test.k2005h2005 <- ind.test(x=k.2005,y=h.2005,bw.x=NULL,bw.y=NULL,nb=B.se)
	ind.test.y1990y2005 <- ind.test(x=y.1990,y=y.2005,bw.x=NULL,bw.y=NULL,nb=B.se)

	## Test for symmetry - symmetric about the mean
	ymean.1960 <- y.1960 - mean(y.1960)
	ymean.1975 <- y.1975 - mean(y.1975)
	ymean.1990 <- y.1990 - mean(y.1990)
	ymean.2005 <- y.2005 - mean(y.2005)

	symmetry.test.y1960 <- symmetry.test(x=ymean.1960,bw=NULL,nb=B.se)
	symmetry.test.y1975 <- symmetry.test(x=ymean.1975,bw=NULL,nb=B.se)
	symmetry.test.y1990 <- symmetry.test(x=ymean.1990,bw=NULL,nb=B.se)
	symmetry.test.y2005 <- symmetry.test(x=ymean.2005,bw=NULL,nb=B.se)

	## Silverman test for multimodality, with and without calibration
	bump.uncal.y1960 <- bump(xt=y.1960,c=0,b=B.se,p=2)
	bump.uncal.y1975 <- bump(xt=y.1975,c=0,b=B.se,p=2)
	bump.uncal.y1990 <- bump(xt=y.1990,c=0,b=B.se,p=2)
	bump.uncal.y2005 <- bump(xt=y.2005,c=0,b=B.se,p=2)

	bump.cal.y1960 <- bump(xt=y.1960,c=1,b=B.se,p=2)
	bump.cal.y1975 <- bump(xt=y.1975,c=1,b=B.se,p=2)
	bump.cal.y1990 <- bump(xt=y.1990,c=1,b=B.se,p=2)
	bump.cal.y2005 <- bump(xt=y.2005,c=1,b=B.se,p=2)

	###################################################################

	##  Figures

	###################################################################

	## 1960 vs 2005
	x.plot <- as.matrix(y.1960/mean(y))[order(y.1960),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	plot(x.plot,y.plot,type='l',lwd=2,col="black",lty=1,
		ylim=c(0,1),xlim=c(0,5),xlab="output per worker",ylab="density")

	x.plot <- as.matrix(y.2005/mean(y))[order(y.2005),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	lines(x.plot,y.plot,lwd=2,col="black",lty=4)

	legend(3.35,0.85,legend=c("1960","2005"),
		lty=c(1,2),
		lwd=rep(2,5),
		col=c("black","black"))

	dev.new()

	## OECD vs non-OECD
	x.plot <- as.matrix(y.oecd/mean(y))[order(y.oecd),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	plot(x.plot,y.plot,type='l',lwd=2,col="black",lty=1,
		xlim=c(0,5),ylim=c(0,1),xlab="output per worker",ylab="density")

	x.plot <- as.matrix(y.nonoecd/mean(y))[order(y.nonoecd),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	lines(x.plot,y.plot,lwd=2,col="black",lty=4)

	legend(3.35,0.85,legend=c("OECD","non-OECD"),
		lty=c(1,2),
		lwd=rep(2,5),
		col=c("black","black"))

	dev.new()

	## Normality
	x.plot <- as.matrix(y.2005/mean(y.2005))[order(y.2005),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	plot(x.plot,y.plot,type='l',lwd=2,col="black",lty=1,
		xlim=c(0,4),ylim=c(0,0.8),xlab="output per worker",ylab="density")

	x.plot <- as.matrix(k.2005/mean(k.2005))[order(k.2005),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	lines(x.plot,y.plot,lwd=2,col="black",lty=5)

	x.plot <- as.matrix(h.2005/mean(h.2005))[order(h.2005),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	lines(x.plot,y.plot,lwd=2,col="black",lty=4)

	legend(2.70,0.80,legend=c("Output","Physical capital", "Human capital"),
		lty=c(1,2,3),
		lwd=rep(2,5),
		col=c("black","black","black"))

	dev.new()

	## Symmetry
	x.plot <- as.matrix(y.2005/mean(y.2005)-1)[order(ymean.2005),]
	y.plot <- kdensity(x.plot)
	y.plot <- y.plot$est.den

	plot(x.plot,y.plot,type='l',lwd=2,col="black",lty=1,
		xlab="(centered) output per worker",ylab="density")

	abline(v=0)

	###################################################################################

	## Printing p-values

	###################################################################################

	li.test.y1960y2005$p.value.norm
	li.test.oecdnonoecd$p.value.norm

	fan.test.y2005$p.value.norm
	fan.test.k2005$p.value.norm
	fan.test.h2005$p.value.norm

	ind.test.k2005h2005$p.value.norm
	ind.test.y1990y2005$p.value.norm

	symmetry.test.y1960$p.value.norm
	symmetry.test.y1975$p.value.norm
	symmetry.test.y1990$p.value.norm
	symmetry.test.y2005$p.value.norm

	bump.cal.y1960$p.values[3]
	bump.cal.y1975$p.values[3]
	bump.cal.y1990$p.values[3]
	bump.cal.y2005$p.values[3]



