clear
set more off
capture log close
log using filter-2, replace
use ${ITSUS_DATA}/quarterly, clear
describe
keep if !missing(gdp)
tsset
tsline gdp
graph export FI_gdp.eps, replace
replace gdp = gdp/1000
tsline gdp, yscale(log)
graph export FI_loggdp.eps, replace
use ${ITSUS_DATA}/monthly, clear
keep if !missing(unrate)
tsset
tsline unrate
graph export FI_unrate.eps, replace
log close
