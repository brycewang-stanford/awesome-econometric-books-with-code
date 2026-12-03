set more off
capture log close
log using forecast-2a, replace
use ${ITSUS_DATA}/currcomp, clear
tsline currcomp, ytitle($ billions)
graph export FO_cc.eps, replace
tsline currcomp if year>1997, ytitle($ billions)
graph export FO_cc98.eps, replace
generate lcc = log(currcomp)
label variable lcc "Log(currency component of M1)"
generate wdate = wofd(date)
label variable wdate "Date"
//tsset wdate, weekly
log close
