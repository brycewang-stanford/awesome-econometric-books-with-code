* Extensions (2024), Section 4: RD designs with discrete running variables
* -- Stata reference run of the authors' CIT_2024_CUP_discrete.do (Lindo,
* Sanders and Oreopoulos 2010, academic probation).
clear all
do cit_setup.do
parity_open ch14
use "$cit/CIT_2024_CUP_discrete.dta", clear
global covariates "hsgrade_pct totcredits_year1 age_at_entry male bpl_north_america"

* Descriptive statistics (not reported)
psum sec14_0_tab nextGPA X T $covariates

* Snippets 18-19  Observations and distinct values of the score
count if X != .
psc ex14_18 r(N)
egen byte _tag = tag(X) if X != .
count if _tag
psc ex14_19 r(N)
drop _tag

* Table 6  Observations at the mass points closest to the cutoff, by campus
forvalues k = 1/3 {
    preserve
    gen obs = 1
    collapse (sum) obs, by(X T loc_campus`k')
    keep if loc_campus`k' == 1 & abs(X) <= 0.03 & X != 0.03
    sort X
    forvalues j = 1/`=_N' {
        file write pfile "sec14_6_tab_campus`k',x`j'," %21.0g (X[`j']) "," %21.0g (obs[`j']) _n
    }
    restore
}

* Snippet 20  Density test without the binomial tests
rddensity X, nobinomial
prdens ex14_20

* A covariate (not reported)
rdrobust hsgrade_pct X, bwselect(cerrd)
prd ex14_20_cov
rdplot hsgrade_pct X, hide
prplot ex14_20_plot

* Table 7  RD effects on predetermined covariates (CER-optimal bandwidth)
foreach y of global covariates {
    rdrobust `y' X, all bwselect(cerrd)
    prd sec14_7_tab_`y'
}

* RD plots of the outcome (Figure 11 and one not reported)
rdplot nextGPA X, binselect(esmv) hide
prplot ex14_20_out
rdplot nextGPA X, hide
prplot sec14_11_fig

* Snippets 21-22  rdrobust on the outcome
rdrobust nextGPA X, kernel(triangular) p(1) bwselect(mserd)
prd ex14_21
rdrobust nextGPA X
prd ex14_22

* Snippet 23  Standard errors clustered by the value of the score
gen clustervar = X
rdrobust nextGPA X, kernel(triangular) p(1) bwselect(mserd) vce(cluster clustervar)
prd ex14_23

* Snippet 24  rdrobust on the data collapsed to the mass points
preserve
collapse (mean) nextGPA, by(X)
rdrobust nextGPA X
prd ex14_24
restore

* Binomial test with rdwinselect (not reported) and by hand (Snippet 25)
rdwinselect X, wmin(0.01) nwindows(1) cutoff(0.000005)
prws ex14_24_bin
bitesti 275 67 1/2
psc ex14_25 r(p)

* Table 8  Local randomization on the covariates in [-0.005, 0.01]
rdrandinf hsgrade_pct X, seed(50) wl(-.005) wr(.01)
prri ex14_25_cov
foreach y of global covariates {
    rdrandinf `y' X, wl(-0.005) wr(0.01) seed(50)
    prri sec14_8_tab_`y'
}

* Snippet 26  Window selection with covariates
rdwinselect X $covariates, cutoff(0.00005) wmin(0.01) wstep(0.01) seed(50) level(0.135)
prws ex14_26
psc ex14_26_w r(w_right)

* Snippet 27  Local randomization on the outcome
rdrandinf nextGPA X, seed(50) wl(-0.005) wr(0.01)
prri ex14_27

* RD plots of the covariates (not reported)
foreach y of global covariates {
    rdplot `y' X, hide
    prplot ex14_27_plot_`y'
}
parity_close
