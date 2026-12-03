* Cameron and Trivedi, Chapter 21 -- linear panel models (mma21p1panfeandre.do,
* mma21p2panmanual.do, mma21p3panresiduals.do, mma21p4pangls.do): PSID hours
* and wages, 532 men, 1979-1988. The panel bootstraps use the shared draws of
* mma_sim.py; a resampled individual drawn twice becomes two panels
* (idcluster), not one as in Stata 8's -bootstrap, cluster(id)-.
clear all
do mma_setup.do
parity_open ch21
set matsize 600

capture program drop corrlow
program define corrlow
    * the lower triangle of the year-by-year correlation matrix
    syntax varlist, id(name) years(numlist)
    quietly corr `varlist'
    matrix C = r(C)
    local nyr : word count `years'
    local out
    forvalues j = 1/`nyr' {
        forvalues i = `=`j'+1'/`nyr' {
            local yj : word `j' of `years'
            local yi : word `i' of `years'
            local out `out' c`yj'_`yi' `: di %21.0g C[`i',`j']'
        }
    }
    pnum `id' `out'
end

capture program drop bootsd
program define bootsd
    * the standard deviations of the posted replications -> pnum
    args id file
    preserve
    use `file', clear
    local out
    foreach v of varlist * {
        quietly summarize `v'
        local out `out' `v' `: di %21.0g r(sd)'
    }
    pnum `id' `out'
    restore
end

infile lnhr lnwg kids ageh agesq disab id year using "$mma/MOM.dat", clear
xtset id year
save "$mma/mom_ch21.dta", replace

* ---- Table 21.1 ----
regress lnhr lnwg
pex sec21_3_pols
regress lnhr lnwg, robust
pex sec21_3_pols_het
regress lnhr lnwg, cluster(id)
pex sec21_3_pols_panel
xtreg lnhr lnwg, be
pex sec21_3_be
xtreg lnhr lnwg, fe
pex sec21_3_fe
estimates store feiid
gen dlnhr = D.lnhr
gen dlnwg = D.lnwg
regress dlnhr dlnwg
pex sec21_3_fd
regress dlnhr dlnwg, robust
pex sec21_3_fd_het
regress dlnhr dlnwg, cluster(id)
pex sec21_3_fd_panel
xtreg lnhr lnwg, re
pex sec21_3_re
estimates store reglsiid
pnum sec21_3_re_sigmas sigma_u e(sigma_u) sigma_e e(sigma_e) theta e(theta)
scalar lamregls = 1 - sqrt(e(sigma_e)^2/(e(g_avg)*e(sigma_u)^2 + e(sigma_e)^2))
xtreg lnhr lnwg, mle
pex sec21_3_remle
pnum sec21_3_remle_sigmas sigma_u e(sigma_u) sigma_e e(sigma_e) ll e(ll)
scalar lamremle = 1 - sqrt(e(sigma_e)^2/(e(g_avg)*e(sigma_u)^2 + e(sigma_e)^2))
xtreg lnhr lnwg, pa
pex sec21_3_pa
hausman feiid reglsiid
psc sec21_3_hausman r(chi2)
pnum sec21_3_lambda regls lamregls remle lamremle

* ---- 21.3 transformed data (mma21p2panmanual.do) ----
foreach v in lnhr lnwg {
    bysort id: egen ave`v' = mean(`v')
    gen md`v' = `v' - ave`v'
    gen reglsd`v' = `v' - lamregls*ave`v'
    gen remled`v' = `v' - lamremle*ave`v'
}
foreach k in md reglsd remled {
    local s = cond("`k'" == "md", "fe", cond("`k'" == "reglsd", "regls", "remle"))
    regress `k'lnhr `k'lnwg
    pex sec21_3_`s'_ols
    regress `k'lnhr `k'lnwg, cluster(id)
    pex sec21_3_`s'_ols_panel
    regress `k'lnhr `k'lnwg, robust
    pex sec21_3_`s'_ols_het
}
regress reglsdlnhr reglsdlnwg mdlnwg
local hn = (_b[mdlnwg]/_se[mdlnwg])^2
regress reglsdlnhr reglsdlnwg mdlnwg, cluster(id)
pnum sec21_3_hausman_aux nonrobust `hn' robust (_b[mdlnwg]/_se[mdlnwg])^2
save "$mma/mom2_ch21.dta", replace
preserve
bysort id: keep if _n == 1
regress avelnhr avelnwg
pex sec21_3_be_ols
regress avelnhr avelnwg, robust
pex sec21_3_be_ols_het
pbootw ch21_be
tempname pb
tempfile fb
postfile `pb' double(lnwg cons) using `fb'
forvalues r = 1/200 {
    quietly regress avelnhr avelnwg [fweight=w`r']
    post `pb' (_b[avelnwg]) (_b[_cons])
}
postclose `pb'
bootsd sec21_3_bootse_be_ols `fb'
restore

* ---- 21.5 Tables 21.2-21.3: correlations over time ----
use "$mma/mom_ch21.dta", clear
regress lnhr lnwg
predict upols, residuals
xtreg lnhr lnwg, fe
predict ufe, e
xtreg lnhr lnwg, re
predict ure, e
regress D.lnhr D.lnwg
predict ufdiff, residuals
gen dlnhr = D.lnhr
gen dlnwg = D.lnwg
keep lnhr lnwg upols ufe ure dlnhr dlnwg ufdiff id year
reshape wide lnhr lnwg upols ufe ure dlnhr dlnwg ufdiff, i(id) j(year)
foreach v in lnhr lnwg upols ure ufe dlnhr dlnwg ufdiff {
    local first = cond(substr("`v'", 1, 1) == "d" | "`v'" == "ufdiff", 1980, 1979)
    local vl
    local yl
    forvalues y = `first'/1988 {
        local vl `vl' `v'`y'
        local yl `yl' `y'
    }
    corrlow `vl', id(sec21_5_corr_`v') years(`yl')
}
use "$mma/mom_ch21.dta", clear
local out
forvalues i = 1/2 {
    quietly corr lnhr L.lnhr if id == `i'
    local out `out' id`i' `: di %21.0g r(rho)'
}
pnum sec21_5_tscorr `out'

* ---- 21.5.2 Table 21.4: GEE ----
xtgee lnhr lnwg, corr(independent)
pex sec21_5_gee_ind
xtgee lnhr lnwg, corr(independent) vce(robust)
pex sec21_5_gee_ind_robust
xtgee lnhr lnwg, corr(exchangeable)
pex sec21_5_gee_exch
xtgee lnhr lnwg, corr(exchangeable) vce(robust)
pex sec21_5_gee_exch_robust
xtgee lnhr lnwg, corr(ar 1)
pex sec21_5_gee_ar1
xtgee lnhr lnwg, corr(ar 1) vce(robust)
pex sec21_5_gee_ar1_robust
capture noisily xtgee lnhr lnwg, corr(unstructured)
if _rc == 0 pex sec21_5_gee_unstr
capture noisily xtgee lnhr lnwg, corr(unstructured) vce(robust)
if _rc == 0 pex sec21_5_gee_unstr_robust

* ---- panel bootstraps: 500 resamples of individuals ----
use "$mma/mom2_ch21.dta", clear
sort id year
pbootw ch21_mom
local ests pols be fe fd re remle fe_ols regls_ols remle_ols gee_ind gee_exch gee_ar1
tempname pp
tempfile fp
local vars
foreach e of local ests {
    local vars `vars' `e'_b `e'_c
}
postfile `pp' double(`vars') using `fp'
forvalues r = 1/500 {
    preserve
    quietly {
        keep if w`r' > 0
        expand w`r'
        bysort id year: gen int k = _n
        replace id = id*1000 + k
        xtset id year
        local p
        regress lnhr lnwg
        local p `p' (`: di %21.0g _b[lnwg]') (`: di %21.0g _b[_cons]')
        xtreg lnhr lnwg, be
        local p `p' (`: di %21.0g _b[lnwg]') (`: di %21.0g _b[_cons]')
        xtreg lnhr lnwg, fe
        local p `p' (`: di %21.0g _b[lnwg]') (`: di %21.0g _b[_cons]')
        regress dlnhr dlnwg
        local p `p' (`: di %21.0g _b[dlnwg]') (`: di %21.0g _b[_cons]')
        xtreg lnhr lnwg, re
        local p `p' (`: di %21.0g _b[lnwg]') (`: di %21.0g _b[_cons]')
        xtreg lnhr lnwg, mle
        local p `p' (`: di %21.0g _b[lnwg]') (`: di %21.0g _b[_cons]')
        foreach k in md reglsd remled {
            regress `k'lnhr `k'lnwg
            local p `p' (`: di %21.0g _b[`k'lnwg]') (`: di %21.0g _b[_cons]')
        }
        foreach c in independent exchangeable "ar 1" {
            xtgee lnhr lnwg, corr(`c')
            local p `p' (`: di %21.0g _b[lnwg]') (`: di %21.0g _b[_cons]')
        }
        post `pp' `p'
    }
    restore
}
postclose `pp'
preserve
use `fp', clear
foreach e of local ests {
    quietly summarize `e'_b
    local sb = r(sd)
    quietly summarize `e'_c
    local sc = r(sd)
    local id = cond(substr("`e'", 1, 4) == "gee_", "sec21_5_bootse_`e'", "sec21_3_bootse_`e'")
    pnum `id' lnwg `sb' cons `sc'
}
restore

parity_close
