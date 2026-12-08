* Gerber and Green, Field Experiments, Chapter 11 (ch11.do).
clear all
do gg_setup.do
parity_open ch11

* Figure 11.1: normal-normal update of a N(0, 2^2) prior with an estimate of 10 (s.e. 1)
local wp = 1 / 2^2
local we = 1 / 1^2
pnum ex11_1_posterior mean (`wp'*0+`we'*10)/(`wp'+`we') sd sqrt(1/(`wp'+`we'))

* Figures 11.2 and 11.3 (Dupas 2010)
use "$data/Dupas_WorkingPaper_2010.dta", clear
gen double logprice = ln(price)
regress purchaserate price
pex ex11_2_lin
local r1 = e(r2)
regress logitr price
pex ex11_2_logit
local r2 = e(r2)
regress purchaserate logprice
pex ex11_3_lin
local r3 = e(r2)
regress logitr logprice
pex ex11_3_logit
local r4 = e(r2)
pnum ex11_3_r2 fig11_2_lin `r1' fig11_2_logit `r2' fig11_3_lin `r3' fig11_3_logit `r4'

parity_close
