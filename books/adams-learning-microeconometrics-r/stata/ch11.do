* Adams, Learning Microeconometrics with R -- Chapter 11, mixture models (ch11.do).
clear all
do adm_setup.do
parity_open ch11

use "$adm/pubtwins.dta", clear
keep if !missing(first)
regress dlwage deduc
pex sec11_4_lm1
regress dlwage deduc duncov dmaried dtenure
pex sec11_4_lm2

parity_close
