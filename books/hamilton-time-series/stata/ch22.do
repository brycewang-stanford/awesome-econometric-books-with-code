* Hamilton, Time Series Analysis, Chapter 22 (RcompHam94 p697.R): Markov switching.
clear all
do ham_setup.do
parity_open ch22

hamq gnpdata
keep if inrange(q, tq(1951q1), tq(1984q2))
gen double g = 100*ln(GNP) - 100*ln(L.GNP)

regress g L(1/4).g
pex ex22_697_ols

mswitch ar g, ar(1/4)
psc ex22_697_ms_ll e(ll)
local N = e(N)
local sig = exp(_b[lnsigma:_cons])
local sigse = `sig'*_se[lnsigma:_cons]
gen byte insample = e(sample)
predict double pf1 pf2 if insample, pr smethod(filter)
predict double ps1 ps2 if insample, pr smethod(smooth)
estat transition
matrix P = r(prob)
matrix S = r(se)
local p11 = P[1,1]
local p11se = S[1,1]
local p21 = P[1,3]
local p21se = S[1,3]
foreach k in 1 2 3 4 {
    file write pfile "ex22_697_ms,ar`k'," %21.0g (_b[g:L`k'.ar]) "," %21.0g (_se[g:L`k'.ar]) _n
}
file write pfile "ex22_697_ms,mu1," %21.0g (_b[State1:_cons]) "," %21.0g (_se[State1:_cons]) _n
file write pfile "ex22_697_ms,mu2," %21.0g (_b[State2:_cons]) "," %21.0g (_se[State2:_cons]) _n
file write pfile "ex22_697_ms,sig," %21.0g (`sig') "," %21.0g (`sigse') _n
file write pfile "ex22_697_ms,p11," %21.0g (`p11') "," %21.0g (`p11se') _n
file write pfile "ex22_697_ms,p21," %21.0g (`p21') "," %21.0g (`p21se') _n
file write pfile "ex22_697_ms,_N," %21.0g (`N') "," _n

keep if insample
local n = _N
forvalues t = 1/`n' {
    file write pfile "ex22_697_filtered,t`t'," %21.0g (pf1[`t']) ",0" _n
}
forvalues t = 1/`n' {
    file write pfile "ex22_697_smoothed,t`t'," %21.0g (ps1[`t']) ",0" _n
}

parity_close
