* Cameron and Trivedi, Chapter 23 -- nonlinear panel models
* (mma23p1pannonlin.do): patents and R&D, Poisson panel estimators. The panel
* bootstraps use the shared draws of mma_sim.py (a firm drawn twice becomes
* two panels).
clear all
do mma_setup.do
parity_open ch23

infile CUSIP ARDSSIC SCISECT LOGK SUMPAT LOGR70 LOGR71 LOGR72 LOGR73 /*
   */ LOGR74 LOGR75 LOGR76 LOGR77 LOGR78 LOGR79 PAT70 PAT71 PAT72 /*
   */ PAT73 PAT74 PAT75 PAT76 PAT77 PAT78 PAT79 using "$mma/patr7079.asc", clear
gen id = _n
reshape long PAT LOGR, i(id) j(year)
gen NEWPAT = PAT
replace NEWPAT = 0.5 if NEWPAT == 0
gen LPAT = ln(NEWPAT)
drop if year < 75
xtset id year

* ---- linear models of log patents ----
regress LPAT LOGR, cluster(id)
pex sec23_3_lin_ols_panel
xtreg LPAT LOGR, fe
pex sec23_3_lin_fe
xtreg LPAT LOGR, re
pex sec23_3_lin_re

* ---- Table 23.1 ----
poisson PAT LOGR
pex sec23_3_poisson
poisson PAT LOGR, robust
pex sec23_3_poisson_het
poisson PAT LOGR, cluster(id)
pex sec23_3_poisson_panel
xtpoisson PAT LOGR, fe
pex sec23_3_poisson_fe
xtpoisson PAT LOGR, re
pex sec23_3_poisson_re
pnum sec23_3_poisson_re_aux ln_alpha _b[/lnalpha] se_ln_alpha _se[/lnalpha] ll e(ll)
* xtpoisson, re normal stops here ("initial values not feasible"); mepoisson
* fits the same model (12-point adaptive quadrature)
mepoisson PAT LOGR || id:, intpoints(12) tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12)
pex sec23_3_poisson_re_normal
pnum sec23_3_poisson_re_normal_aux ln_sig2u ln(_b[/var(_cons[id])]) /*
    */ se_ln_sig2u _se[/var(_cons[id])]/_b[/var(_cons[id])] ll e(ll)
xtpoisson PAT LOGR, pa
pex sec23_3_poisson_pa
xtpoisson PAT LOGR, pa vce(robust)
pex sec23_3_poisson_pa_panel
xtgee PAT LOGR, corr(independent) family(gaussian) link(log)
pex sec23_3_nls
xtgee PAT LOGR, corr(independent) family(gaussian) link(log) vce(robust)
pex sec23_3_nls_panel

* ---- panel bootstraps ----
sort id year
pbootw ch23_pat
tempname pp
tempfile fp
postfile `pp' double(poisson_b poisson_c poisson_fe_b poisson_re_b poisson_re_c /*
    */ poisson_pa_b poisson_pa_c nls_b nls_c) using `fp'
forvalues r = 1/500 {
    preserve
    quietly {
        keep if w`r' > 0
        expand w`r'
        bysort id year: gen int k = _n
        replace id = id*1000 + k
        xtset id year
        poisson PAT LOGR
        local p (`: di %21.0g _b[LOGR]') (`: di %21.0g _b[_cons]')
        xtpoisson PAT LOGR, fe
        local p `p' (`: di %21.0g _b[LOGR]')
        xtpoisson PAT LOGR, re
        local p `p' (`: di %21.0g _b[LOGR]') (`: di %21.0g _b[_cons]')
        xtpoisson PAT LOGR, pa
        local p `p' (`: di %21.0g _b[LOGR]') (`: di %21.0g _b[_cons]')
        xtgee PAT LOGR, corr(independent) family(gaussian) link(log)
        local p `p' (`: di %21.0g _b[LOGR]') (`: di %21.0g _b[_cons]')
        post `pp' `p'
    }
    restore
}
postclose `pp'
use `fp', clear
foreach e in poisson poisson_fe poisson_re poisson_pa nls {
    quietly summarize `e'_b
    local out LOGR `: di %21.0g r(sd)'
    capture confirm variable `e'_c
    if _rc == 0 {
        quietly summarize `e'_c
        local out `out' cons `: di %21.0g r(sd)'
    }
    pnum sec23_3_bootse_`e' `out'
}

parity_close
