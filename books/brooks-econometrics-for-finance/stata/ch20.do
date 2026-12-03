* Brooks, Chapter 20 -- seasonality and Markov switching (ch20.do)
clear all
do bf_setup.do
parity_open ch20
use "$bf/macro.dta", clear
gen double dspread = bminusa - bminusa[_n-1]
gen double dcredit = ccredit - ccredit[_n-1]
gen double dprod = indpro - indpro[_n-1]
gen double dmoney = m1supply - m1supply[_n-1]
gen double inflation = 100*ln(cpi/cpi[_n-1])
gen double dinflation = inflation - inflation[_n-1]
gen double term = ustb10y - ustb3m
gen double rterm = term - term[_n-1]
gen double ermsoft = 100*ln(microsoft/microsoft[_n-1]) - ustb3m/12
gen double ersandp = 100*ln(sandp/sandp[_n-1]) - ustb3m/12
drop if missing(dinflation)
gen apr00dum = date == td(01apr2000)
gen dec00dum = date == td(01dec2000)
gen jandum = month(date) == 1
regress ermsoft ersandp dprod dcredit dinflation dmoney dspread rterm apr00dum dec00dum jandum
pex sec20_1_jandum

use "$bf/UKHP.dta", clear
rename average_house_price hp
gen double dhp = 100*(hp - hp[_n-1])/hp[_n-1]
drop in 1
gen m = mofd(month)
tsset m, monthly
mswitch dr dhp, varswitch tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12) iterate(1000)
* State1 is the state with the lower mean, as in sp.mswitch
assert _b[State1:_cons] < _b[State2:_cons]
local ll = e(ll)
file write pfile "sec20_2_mswitch,cons_s1," %21.0g (_b[State1:_cons]) "," %21.0g (_se[State1:_cons]) _n
file write pfile "sec20_2_mswitch,cons_s2," %21.0g (_b[State2:_cons]) "," %21.0g (_se[State2:_cons]) _n
file write pfile "sec20_2_mswitch,sigma_s1," %21.0g (exp(_b[lnsigma1:_cons])) "," %21.0g (exp(_b[lnsigma1:_cons])*_se[lnsigma1:_cons]) _n
file write pfile "sec20_2_mswitch,sigma_s2," %21.0g (exp(_b[lnsigma2:_cons])) "," %21.0g (exp(_b[lnsigma2:_cons])*_se[lnsigma2:_cons]) _n
estat transition
matrix P = r(prob)
matrix S = r(se)
file write pfile "sec20_2_mswitch,p11," %21.0g (P[1,1]) "," %21.0g (S[1,1]) _n
file write pfile "sec20_2_mswitch,p21," %21.0g (P[1,3]) "," %21.0g (S[1,3]) _n
file write pfile "sec20_2_mswitch,_N," %21.0g (e(N)) "," _n
psc sec20_2_mswitch_ll `ll'
estat duration
pnum sec20_2_duration d1 r(d1) d2 r(d2)
parity_close
