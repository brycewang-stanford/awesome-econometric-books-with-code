* Cameron and Trivedi, Chapter 9 -- semiparametric methods: kernel density
* and nonparametric regression (mma09p1np.do, mma09p2npmore.do).
* Figures are compared through their numbers: densities and regression
* curves evaluated on fixed grids.
clear all
do mma_setup.do
parity_open ch09

* ---- 9.2 kernel density of log hourly wage (PSID, age 36) ----
infile intnum persnum age educatn earnings hours sex married hwage lnhwage using "$mma/mma09p1np.asc", clear
quietly summarize lnhwage, detail
local sadj = min(r(sd), (r(p75)-r(p25))/1.349)
local n = r(N)
local bwepan2 = 1.3643*1.7188*`sadj'/(`n'^0.2)
local bwgauss = 1.3643*0.7764*`sadj'/(`n'^0.2)
local bwbiweight = 1.3643*2.0362*`sadj'/(`n'^0.2)
local bwrectang = 0.5*1.3643*1.3510*`sadj'/(`n'^0.2)
pnum sec9_2_bandwidths sadj `sadj' epan2 `bwepan2' gauss `bwgauss' biweight `bwbiweight' rectangle `bwrectang'
gen g = 0.25*_n if _n <= 18
local j = 0
foreach spec in "epan2 `bwepan2'" "epan2 `=0.5*`bwepan2''" "epan2 `=2*`bwepan2''" "gauss `bwgauss'" "biweight `bwbiweight'" "rectangle `bwrectang'" {
    local ++j
    gettoken k w : spec
    capture drop f
    kdensity lnhwage, `k' bwidth(`w') at(g) generate(f) nograph
    file write pfile "sec9_2_kdensity_`j',_N," %21.0g (`n') "," _n
    forvalues i = 1/18 {
        file write pfile "sec9_2_kdensity_`j',f`i'," %21.0g (f[`i']) ",0" _n
    }
}
* nonparametric regression of log wage on schooling: kernreg as local
* constant and local linear lpoly
gen e = 7 + _n if _n <= 11
foreach deg in 0 1 {
    capture drop m
    lpoly lnhwage educatn, degree(`deg') kernel(epan2) bwidth(3) at(e) generate(m) nograph
    forvalues i = 1/11 {
        file write pfile "sec9_4_lpoly_deg`deg',m`i'," %21.0g (m[`i']) ",0" _n
    }
}
* lowess (Figure 9.3) and the centred kNN running mean; with tied schooling
* the fit depends on the row order, so sort by schooling and the ids. With
* bwidth(0.1) the fit is missing where the neighbourhood has one schooling
* value (skipped)
sort educatn intnum persnum
foreach b in 8 4 1 {
    capture drop m
    lowess lnhwage educatn, bwidth(0.`b') generate(m) nograph
    forvalues i = 1/`=_N' {
        if !missing(m[`i']) file write pfile "sec9_4_lowess_bw0`b',m`i'," %21.0g (m[`i']) ",0" _n
    }
}
capture drop m
lowess lnhwage educatn, bwidth(0.3) mean noweight generate(m) nograph
forvalues i = 1/`=_N' {
    file write pfile "sec9_4_knn,m`i'," %21.0g (m[`i']) ",0" _n
}

* ---- 9.4-9.5 nonparametric regression on generated data ----
infile y x using "$mma/mma09p2npmore.asc", clear
gen xsquared = x^2
gen xcubed = x^3
regress y x xsquared xcubed
pex sec9_4_cubic
* centered 5-point moving average, shorter at the ends
gen yma5 = (y[_n-2] + y[_n-1] + y + y[_n+1] + y[_n+2])/5
replace yma5 = (y[_n]+y[_n+1]+y[_n+2])/3 if _n==1
replace yma5 = (y[_n-1]+y[_n]+y[_n+1]+y[_n+2])/4 if _n==2
replace yma5 = (y[_n+1]+y[_n]+y[_n-1]+y[_n-2])/4 if _n==99
replace yma5 = (y[_n]+y[_n-1]+y[_n-2])/3 if _n==100
quietly summarize yma5
pnum sec9_4_ma5 mean r(mean) sd r(sd) y1 yma5[1] y2 yma5[2] y50 yma5[50] y99 yma5[99] y100 yma5[100]
* kernel regression, uniform kernel, bandwidth 12 (kernreg kercode(1))
gen e = 10*_n if _n <= 10
foreach k in rectangle epan2 {
    foreach deg in 0 1 {
        capture drop m
        lpoly y x, degree(`deg') kernel(`k') bwidth(12) at(e) generate(m) nograph
        forvalues i = 1/10 {
            file write pfile "sec9_5_lpoly_`k'_deg`deg',m`i'," %21.0g (m[`i']) ",0" _n
        }
    }
}

parity_close
