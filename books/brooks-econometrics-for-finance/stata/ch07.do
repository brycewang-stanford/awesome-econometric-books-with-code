* Brooks, Chapter 7 -- APT-style regression and forward selection (ch07.do)
clear all
do bf_setup.do
parity_open ch07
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
regress ermsoft ersandp dprod dcredit dinflation dmoney dspread rterm
pex sec7_1_apt
test dprod dcredit dmoney dspread
psc sec7_1_joint_F r(F)

* the guide's forward selection: p-value of each candidate added alone
drop if missing(dinflation)
local keep
foreach c in dprod dcredit dinflation dmoney dspread rterm {
    quietly regress ermsoft ersandp `c'
    local p = 2*ttail(e(df_r), abs(_b[`c']/_se[`c']))
    pnum sec7_2_candidate_p `c' `p'
}
* candidates with p < 0.2 in increasing order of p (rterm, dinflation)
regress ermsoft ersandp rterm dinflation
pex sec7_2_stepwise
parity_close
