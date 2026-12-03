* Cameron and Trivedi, Chapter 8 -- specification tests and model selection:
* conditional moment tests (mma08p1cmtests.do), nonnested tests
* (mma08p2nonnested.do) and diagnostics (mma08p3diagnostics.do).
clear all
do mma_setup.do
parity_open ch08

* ---- 8.2.6 conditional moment tests after Poisson ----
infile y x2 using "$mma/mma08p1cmtests.asc", clear
poisson y x2
pex sec8_2_poisson
predict yhat
gen s1 = y - yhat
gen s2 = (y - yhat)*x2
gen one = 1
gen mA = (y - yhat)*x2*x2
gen mB1 = (y - yhat)^2 - yhat
gen mB2 = ((y - yhat)^2 - yhat)*x2
gen mC1 = (y - yhat)^2 - y
gen mC2 = ((y - yhat)^2 - y)*x2
gen mD3 = ((y - yhat)^2 - y)*x2*x2
gen d0 = y == 0
gen d1 = y == 1
gen d2 = y == 2
gen mE1 = d0 - exp(-yhat)
gen mE2 = d1 - exp(-yhat)*yhat
gen mE3 = d2 - exp(-yhat)*yhat^2/2
* N times the uncentered R2 of 1 on the moments and the scores
foreach t in A B C D E {
    if "`t'" == "A" local m mA
    if "`t'" == "B" local m mB1 mB2
    if "`t'" == "C" local m mC1 mC2
    if "`t'" == "D" local m mC1 mC2 mD3
    if "`t'" == "E" local m mE1 mE2 mE3
    regress one `m' s1 s2, noconstant
    psc sec8_2_cm_`t' e(N)*e(r2)
    regress one `m', noconstant
    psc sec8_2_cm_`t'_noscores e(N)*e(r2)
}

* ---- 8.5.3 nonnested Poisson models: information criteria and Vuong ----
infile y x2 x3 x2sq x3sq using "$mma/mma08p2nonnested.asc", clear
poisson y x2
pex sec8_5_model1
local ll1 = e(ll)
pnum sec8_5_ic1 aic -2*e(ll)+2*e(k) bic -2*e(ll)+ln(e(N))*e(k) caic -2*e(ll)+(1+ln(e(N)))*e(k)
predict yhatf
poisson y x3 x3sq
pex sec8_5_model2
local ll2 = e(ll)
pnum sec8_5_ic2 aic -2*e(ll)+2*e(k) bic -2*e(ll)+ln(e(N))*e(k) caic -2*e(ll)+(1+ln(e(N)))*e(k)
predict yhatg
gen lnratio = (-yhatf + y*ln(yhatf)) - (-yhatg + y*ln(yhatg))
gen lnratiosq = lnratio^2
quietly summarize lnratiosq
local whatsq = r(sum)/_N - ((`ll1' - `ll2')/_N)^2
pnum sec8_5_vuong LR `ll1'-`ll2' Nwhatsq _N*`whatsq' TLR (`ll1'-`ll2')/sqrt(`whatsq')/sqrt(_N)
* eigenvalues of W for the general (overlapping models) test
gen one = 1
quietly poisson y one x2, noconstant
matrix Vf = e(V)
quietly poisson y one x2, noconstant robust
matrix Bf = syminv(Vf)*e(V)*syminv(Vf)*(_N-1)/_N
quietly poisson y one x3 x3sq, noconstant
matrix Vg = e(V)
quietly poisson y one x3 x3sq, noconstant robust
matrix Bg = syminv(Vg)*e(V)*syminv(Vg)*(_N-1)/_N
gen bf1 = y - yhatf
gen bf2 = (y - yhatf)*x2
gen bg1 = y - yhatg
gen bg2 = (y - yhatg)*x3
gen bg3 = (y - yhatg)*x3sq
matrix accum BB = bf1 bf2 bg1 bg2 bg3, noconstant
matrix Bfg = BB[1..2,3..5]
matrix W = (Bf*Vf, Bfg*Vg \ Bfg'*Vf, Bg*Vg)
mata: st_matrix("ev", sort(Re(eigenvalues(st_matrix("W")))', -1)')
pnum sec8_5_eigen l1 ev[1,1] l2 ev[1,2] l3 ev[1,3] l4 ev[1,4] l5 ev[1,5]

* ---- 8.7.3 diagnostics: R-squared measures and residuals for Poisson ----
infile y x2 x3 using "$mma/mma08p3diagnostics.asc", clear
gen x3sq = x3*x3
poisson y x3 x3sq
pex sec8_7_poisson
predict yhat
local dof = e(N) - e(k)
local llfit = e(ll)
local ll0 = e(ll_0)
quietly summarize y
local ybar = r(mean)
gen tss = (y - `ybar')^2
gen ess = (yhat - `ybar')^2
gen rss = (y - yhat)^2
gen wtss = (y - `ybar')^2/yhat
gen wrss = (y - yhat)^2/yhat
foreach v in tss ess rss wtss wrss {
    quietly summarize `v'
    local `v' = r(mean)
}
quietly correlate y yhat
local rcor = r(rho)^2
gen ylny = cond(y > 0, y*ln(y), 0)
gen lnfmax = -y + ylny - lnfactorial(y)
quietly summarize lnfmax
local llmax = r(sum)
pnum sec8_7_rsq res 1-`rss'/`tss' exp `ess'/`tss' cor `rcor' wrss 1-`wrss'/`wtss' rg (`llfit'-`ll0')/(`llmax'-`ll0') q 1-`llfit'/`ll0' sereg sqrt(`rss'/`dof')
gen raw = y - yhat
gen pearson = (y - yhat)/sqrt(yhat)
gen deviance = sign(y - yhat)*sqrt(2*(-y + ylny) - 2*(-yhat + y*ln(yhat)))
* (the mean of the raw residual is zero up to rounding: not compared)
quietly summarize raw
pnum sec8_7_resid_raw sd r(sd) min r(min) max r(max)
foreach v in pearson deviance {
    quietly summarize `v'
    pnum sec8_7_resid_`v' mean r(mean) sd r(sd) min r(min) max r(max)
}
quietly correlate raw pearson deviance
matrix C = r(C)
pnum sec8_7_resid_corr raw_pearson C[2,1] raw_deviance C[3,1] pearson_deviance C[3,2]

parity_close
