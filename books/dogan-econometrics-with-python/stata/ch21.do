* Doğan and Taşpınar, Introduction to Econometrics with Python,
* Chapter 21 -- Regression with a binary dependent variable (ch21.do).
clear all
do dg_setup.do
parity_open ch21

capture program drop pfit
program define pfit
    * N, log likelihood, AIC and BIC of the last estimation
    args id
    quietly estat ic
    tempname S
    matrix `S' = r(S)
    pnum `id' N el(`S',1,1) ll el(`S',1,3) aic el(`S',1,5) bic el(`S',1,6)
end

capture program drop pdiff
program define pdiff
    * margins at a two-point grid; export the second minus the first
    gettoken id 0 : 0
    estimates store _pd
    quietly margins, at(`0') post
    lincom _b[2._at] - _b[1._at]
    plc `id'
    estimates restore _pd
end

import delimited using "$dg/hmda.csv", asdouble clear
psum sec21_1_summ deny pirat black

regress deny pirat, vce(robust)
pex sec21_2_lpm1
regress deny pirat black, vce(robust)
pex sec21_2_lpm2

psc sec21_3_phi normal(-2+3*0.4)

probit deny pirat, vce(robust)
pex sec21_4_probit1
pfit sec21_4_probit1_fit
pdiff sec21_5_probit1_pdiff pirat=(0.3 0.4)
estimates store p1
margins, dydx(*) atmeans post
pex sec21_6_probit1_pea
estimates restore p1
margins, dydx(*) post
pex sec21_6_probit1_ape

probit deny pirat black, vce(robust)
pex sec21_4_probit2
pfit sec21_4_probit2_fit
estimates store p2
margins, at(pirat=0.3 black=(0 1)) post
pex sec21_5_probit2_pred
estimates restore p2
pdiff sec21_5_probit2_pdiff pirat=0.3 black=(0 1)
margins, dydx(*) atmeans post
pex sec21_6_probit2_pea
estimates restore p2
margins, dydx(*) post
pex sec21_6_probit2_ape

logit deny pirat, vce(robust)
pex sec21_7_logit1
pfit sec21_7_logit1_fit
psc sec21_9_logit1_r2p e(r2_p)
logit deny pirat black, vce(robust)
pex sec21_7_logit2
pfit sec21_7_logit2_fit
psc sec21_9_logit2_r2p e(r2_p)
estimates store l2
margins, at(pirat=0.3 black=(0 1)) post
pex sec21_8_logit2_pred
estimates restore l2
pdiff sec21_8_logit2_pdiff pirat=0.3 black=(0 1)

* pd.cut(lvrat, [0, .799, .95, 1.95]): right-closed intervals
gen lvrat_s = 1 if lvrat > 0 & lvrat <= .799
replace lvrat_s = 2 if lvrat > .799 & lvrat <= .95
replace lvrat_s = 3 if lvrat > .95 & lvrat <= 1.95
count if lvrat_s == 1
local n1 = r(N)
count if lvrat_s == 2
local n2 = r(N)
count if lvrat_s == 3
pnum sec21_10_lvrat_s low `n1' medium `n2' high r(N)
psum sec21_11_summ deny pirat hirat lvrat chist mhist phist unemp selfemp insurance condomin black single hschool

foreach k in 3 4 {
    gen mhist`k' = (mhist == `k')
}
foreach k in 3 4 5 6 {
    gen chist`k' = (chist == `k')
}
local base i.lvrat_s black pirat hirat chist mhist phist insurance selfemp
local x4 i.lvrat_s black pirat hirat chist mhist phist insurance selfemp single hschool unemp
local x5 `x4' condomin mhist3 mhist4 chist3 chist4 chist5 chist6
local x6 i.lvrat_s black pirat hirat c.black#c.pirat c.black#c.hirat chist mhist phist insurance selfemp single hschool unemp

foreach v in pirat hirat chist mhist unemp {
    quietly summarize `v'
    local m`v' = r(mean)
}
local atb black=(0 1) pirat=`mpirat' hirat=`mhirat' lvrat_s=2 chist=`mchist' mhist=`mmhist' phist=0 insurance=0 selfemp=0
local at4 `atb' single=0 hschool=1 unemp=`munemp'
local at5 `at4' condomin=0 mhist3=0 mhist4=0 chist3=0 chist4=0 chist5=0 chist6=0

regress deny `base', vce(robust)
pex sec21_12_m1
pfit sec21_12_m1_fit
pdiff sec21_13_m1_pdiff `atb'
logit deny `base', vce(robust)
pex sec21_12_m2
pfit sec21_12_m2_fit
pdiff sec21_13_m2_pdiff `atb'
probit deny `base', vce(robust)
pex sec21_12_m3
pfit sec21_12_m3_fit
pdiff sec21_13_m3_pdiff `atb'
probit deny `x4', vce(robust)
pex sec21_12_m4
pfit sec21_12_m4_fit
pdiff sec21_13_m4_pdiff `at4'
probit deny `x5', vce(robust)
pex sec21_12_m5
pfit sec21_12_m5_fit
pdiff sec21_13_m5_pdiff `at5'
probit deny `x6', vce(robust)
pex sec21_12_m6
pfit sec21_12_m6_fit
pdiff sec21_13_m6_pdiff `at4'
test c.black#c.pirat c.black#c.hirat
pnum sec21_14_interact chi2 r(chi2) p r(p)

parity_close
