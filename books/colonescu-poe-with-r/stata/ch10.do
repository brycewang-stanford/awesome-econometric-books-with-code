* Colonescu, Principles of Econometrics with R, Chapter 10 (ch10.do).
clear all
do rp_setup.do
parity_open ch10

use "$rp/mroz.dta", clear
preserve
keep if lfp == 1
gen lwage = ln(wage)
gen exper2 = exper^2
regress educ exper exper2 mothereduc
pex sec10_1_first
predict educHat
regress lwage educHat exper exper2
pex sec10_1_second
regress lwage educ exper exper2
pex sec10_1_ols
ivregress 2sls lwage (educ = mothereduc) exper exper2, small
endoglast
pex sec10_1_iv
ivregress 2sls lwage (educ = mothereduc fathereduc) exper exper2, small
estat firststage
local weak = el(r(singleresults),1,4)
estat endogenous
local wh = r(wu)
estat overid
local sargan = r(sargan)
endoglast
pex sec10_1_iv2
pnum sec10_2_diag weak `weak' wu_hausman `wh' sargan `sargan'
regress educ exper exper2 mothereduc fathereduc
pex sec10_2_first
test mothereduc fathereduc
psc sec10_2_f r(F)
restore

keep if wage > 0
gen nwifeinc = (faminc - wage*hours)/1000
foreach v in mtr educ mothereduc fathereduc {
    quietly regress `v' kidsl6 nwifeinc
    predict r_`v', resid
}
canon (r_mtr r_educ) (r_mothereduc r_fathereduc)
matrix C = e(ccorr)
local rB = min(C[1,1], C[1,2])
local N = _N
ivregress 2sls hours (mtr educ = mothereduc fathereduc) kidsl6 nwifeinc, small
estat firststage
pnum sec10_2_cd rB `rB' cragg_donald_book ((`N'-4)/2)/((1-`rB'^2)/`rB'^2) min_eigenvalue r(mineig)

parity_close
