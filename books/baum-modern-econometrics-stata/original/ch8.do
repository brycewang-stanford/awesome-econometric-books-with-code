clear all
set scheme stsj

use griliches 
summarize lw s expr tenure rns smsa iq med kww age mrt, separator(0)

ivregress 2sls lw s expr tenure rns smsa i.year (iq = med kww age mrt), first

estat overid

ivreg2 lw s expr tenure rns smsa i.year (iq = med kww age mrt), gmm2s robust

use phillips
summarize cinf unem if !mi(cinf)

ivreg2 cinf (unem = l(2/3).unem), bw(3) gmm2s robust

use griliches
ivreg2 lw s expr tenure rns smsa i.year (iq = med kww age mrt), gmm2s robust orthog(s)


ivreg2 lw s expr tenure rns smsa i.year (iq = med kww age mrt), gmm2s robust orthog(age mrt)

ivreg2 lw s expr tenure rns smsa i.year (iq = med kww), gmm2s robust

ivhettest, all
ivhettest, fitsq all

webuse lutkepohl, clear
ivreg2 investment (income = L(1/2).income), robust bw(5)
actest, lags(8)


actest,lags(8) robust bw(4) kernel(bartlett)

use griliches
ivreg2 lw s expr tenure rns smsa i.year (iq = age mrt), ffirst redundant(mrt)

quietly ivreg2 lw s expr tenure rns smsa i.year (iq = med kww), small
estimates store iv
quietly regress lw s expr tenure rns smsa i.year iq
hausman iv ., constant sigmamore

ivreg2 lw s expr tenure rns smsa i.year (iq=med kww), endog(iq) small

use griliches
ivreg2h lw expr tenure rns smsa (iq =), robust



ivreg2 lw expr tenure rns smsa (iq =_Iyear*), robust

ivreg2h lw expr tenure rns smsa (iq =_Iyear*), z(expr tenure) robust


use griliches, clear
generate wage = exp(lw)
ivregress 2sls wage expr tenure rns smsa i.year (iq s = med kww age), vce(robust)

cfregress wage expr tenure rns smsa i.year (iq = kww age) (s = med age), vce(robust)
