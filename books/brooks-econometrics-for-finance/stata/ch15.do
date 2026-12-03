* Brooks, Chapter 15 -- GMM (ch15.do)
clear all
do bf_setup.do
parity_open ch15
use "$bf/macro.dta", clear
gen double dspread = bminusa - bminusa[_n-1]
gen double dcredit = ccredit - ccredit[_n-1]
gen double dprod = indpro - indpro[_n-1]
gen double dmoney = m1supply - m1supply[_n-1]
gen double inflation = 100*ln(cpi/cpi[_n-1])
gen double term = ustb10y - ustb3m
gen double rterm = term - term[_n-1]
gen double rsandp = 100*ln(sandp/sandp[_n-1])
ivregress gmm inflation dprod dcredit dmoney (rsandp = rterm dspread), wmatrix(unadjusted) vce(robust)
pex sec15_1_inflation
ivregress gmm rsandp dprod dcredit dmoney (inflation = rterm dspread), wmatrix(unadjusted) vce(robust)
pex sec15_2_rsandp
parity_close
