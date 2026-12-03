* Brooks, Chapter 14 -- simultaneous equations by 2SLS (ch14.do)
clear all
do bf_setup.do
parity_open ch14
use "$bf/macro.dta", clear
gen double dspread = bminusa - bminusa[_n-1]
gen double dcredit = ccredit - ccredit[_n-1]
gen double dprod = indpro - indpro[_n-1]
gen double dmoney = m1supply - m1supply[_n-1]
gen double inflation = 100*ln(cpi/cpi[_n-1])
gen double term = ustb10y - ustb3m
gen double rterm = term - term[_n-1]
gen double rsandp = 100*ln(sandp/sandp[_n-1])
ivregress 2sls inflation dprod dcredit dmoney (rsandp = rterm dspread)
pex sec14_1_inflation
ivregress 2sls rsandp dprod dcredit dmoney (inflation = rterm dspread)
pex sec14_2_rsandp
parity_close
