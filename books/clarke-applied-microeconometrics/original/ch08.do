* ---- Estimating QTEs with Experimental Interventions
clear all
set more off

// Load dataset
use "data/Dehejia_Wahba_2002.dta", clear

// data structure
describe
summarize re78 treat
tabulate treat

summarize re78 if treat == 1
summarize re78 if treat == 0
summarize re78 if treat == 0 & data_id == "Dehejia-Wahba Sample"

keep if data_id == "Dehejia-Wahba Sample"

* ---- Estimating QTEs with Experimental Interventions
// Kernel density plot to visualize distribution
twoway kdensity re78 if treat == 1, lcolor(blue) lwidth(thick) ///
  ||   kdensity re78 if treat == 0, lcolor(red) lwidth(thick) ///
       legend(label(1 "Treated") label(2 "Control")) ///

* ---- Estimating QTEs with Experimental Interventions
// Compute the 80th percentile for the treated group
_pctile re78 if treat == 1, p(80)
scalar q80_treated = r(r1)

// Compute the 80th percentile for the control group
_pctile re78 if treat == 0, p(80)
scalar q80_control = r(r1)

// Compute the Quantile Treatment Effect at the 80th percentile
display "QTE(0.8) = " q80_treated - q80_control

* ---- Estimating QTEs with Experimental Interventions
_pctile re78 if treat==1, p(25, 50, 75)
local FY1_25 = r(r1)
local FY1_50 = r(r2)
local FY1_75 = r(r3)

_pctile re78 if treat==0, p(25, 50, 75)
local FY0_25 = r(r1)
local FY0_50 = r(r2)
local FY0_75 = r(r3)

foreach q of numlist 25 50 75 {
    display "QTE at quantile `q' = " `FY1_`q''-`FY0_`q''
}

// Mean calculation
summarize re78 if treat == 1
scalar mean_treated = r(mean)

summarize re78 if treat == 0
scalar mean_control = r(mean)

dis "ATE is: " mean_treated - mean_control

* ---- Estimating QTEs with Experimental Interventions
gen FY1      = .
gen FY0      = .
gen quantile = .
// Generate empirical CDFs for each group
forvalues q=1/99 {
    qui centile re78 if treat == 1, centile(`q')
    qui replace FY1 = r(c_1) in `q'
    qui centile re78 if treat == 0, centile(`q')
    qui replace FY0 = r(c_1) in `q'
    qui replace quantile = `q' in `q'
}
gen diff = FY1-FY0

// Plot both distributions
twoway line quantile FY1, lcolor(blue) lpattern(solid) lwidth(thick) ///
    || line quantile FY0, lcolor(red) lpattern(dash) lwidth(thick) ///
    legend(label(1 "Treated") label(2 "Control"))

* ---- Estimating QTEs with Experimental Interventions
// Plot QTEs
twoway line diff quantile, lpattern(solid) lwidth(thick) ///
ytitle("QTE") xtitle("Quantile")

* ---- Estimating QTEs with Experimental Interventions
qreg re78 treat, quantile(0.8)

* ---- Estimating QTEs with Experimental Interventions
sort treat re78
//drop one unit (with re78=0)
drop in 1
foreach p of numlist 25 50 70 {
    //First, calculate quantile regression:
    qreg re78 treat, quantile(`p')

    // Now calculate percentiles
    _pctile re78 if treat == 1, p(`p')
    local F1 = r(r1) 
    _pctile re78 if treat == 0, p(`p')
    local F0 = r(r1) 
    dis "treat: `F1', control: `F0'"
    dis "effect: " `F1'-`F0'
}

* ---- Estimating QTEs and QTTs with non-Experimental Interventions
use "data/Dehejia_Wahba_2002.dta", clear
keep if data_id=="CPS1"|treat==1

gen age2    = age*age
gen age3    = age*age*age
gen educ2   = education*education
gen u74     = (re74==0)
gen u75     = (re75==0)
gen edure74 = education*re74

local xvars age age2 age3 education educ2 black hisp marr re74 re75 u74 u75 edure74

* ---- Conditional QTEs
// Estimate CQTEs at selected quantiles (10th, 25th, 50th, 75th, 80th)
sqreg re78 treat `xvars', quantile(0.25 0.5 0.75 0.8) reps(100)

* ---- Conditional QTEs
* Create a new frame 
frame create qte_cond
frame change qte_cond
set obs 76  // Set number of observations to match quantiles

gen quantile = (_n+19)/100

gen qte = .
gen qte_se = .

* Estimate QTEs across quantiles 
frame change default

local i = 1
forvalues q=20/95 {
    qui qreg re78 treat `xvars', quantile(0.`q')

    frame change qte_cond
    qui replace qte = _b[treat]     in `i'
    qui replace qte_se = _se[treat] in `i'
    frame change default

    local ++i
}

* ---- Conditional QTEs
frame change qte_cond
// Compute confidence intervals
gen qte_upper = qte + invnormal(0.975) * qte_se
gen qte_lower = qte + invnormal(0.025) * qte_se

// Plot CQTE results
twoway (line qte quantile, lwidth(medium) lcolor(black)) ///
       (line qte_upper quantile, lpattern(dash) lcolor(black)) ///
       (line qte_lower quantile, lpattern(dash) lcolor(black)), ///
       title("Conditional Quantile Treatment Effects") ///
       xtitle("Quantile") ///
       ytitle("Earnings in 1978 (in thousands)") ///
       legend(order(1 "QTT" 2 "95% CI") ring(0) position(6)) ///
       xlabel(0.2(.1)1, format("%03.1f")) 

frame change default

* ---- Conditional QTEs
//NOTE: Requires a number of user-written programmes
//net install ivqte, from("https://raw.githubusercontent.com/bmelly/Stata/main/")
//ssc install moremata
//ssc install kdens

ivqte re78 `xvars' (treat), quantiles(0.25) variance

ivqte re78 `xvars' (treat), quantiles(0.50) variance

ivqte re78 `xvars' (treat), quantiles(0.75) variance

* ---- Unconditional QTEs
* Conditional
ivqte re78 (treat), quantiles(0.25 0.5 0.75 0.8) continuous(age age2 age3 education educ2 re74 re75  edure74) dummy(black hisp marr u74 u75) variance

// Refer to Firpo (2007) Econometrica paper.  In particular, supplement is important
//https://www.econometricsociety.org/publications/econometrica/2007/01/01/efficient-semiparametric-estimation-quantile-treatment-effects/supp/ECTA5407SUPP_0.pdf

* ---- Unconditional QTEs
ivqte re78 (treat), quantiles(0.25 0.5 0.75 0.8) continuous(age age2 age3 education educ2 re74 re75  edure74) dummy(black hisp marr u74 u75) trim(0) variance

* ---- Unconditional QTEs
ivqte re78 (treat), quantiles(0.25 0.5 0.75 0.8) continuous(age age2 age3 education educ2 re74 re75  edure74) dummy(black hisp marr u74 u75) trim(0.05) variance

* ---- Confirming Discontinuities in Treatment Eligility
use data/LondonoVelez_et_al_2020, clear
keep if icfes_per==20142
keep if eligible_saber11==1

* ---- Confirming Discontinuities in Treatment Eligility
egen cut = cut(running_sisben), at(-50(2)50)
egen mean_include = tag(cut)
bysort cut: egen bin =  mean(beneficiary_spp)

local lineopts lcolor(red) fcolor(gs12%50) acolor(gs12%50) lwidth(medthick)

twoway lfitci beneficiary_spp running_sisben if abs(running_sisben)<50 & running_sisben < 0, sort `lineopts' ///
    || lfitci beneficiary_spp running_sisben if abs(running_sisben)<50 & running_sisben >= 0, sort `lineopts' ///
    || scatter bin cut if mean_include==1, mc(black) msize(medlarge) ms(Oh) ///
 legend(order(1 "95% CI" 2 "Linear fit" 5 "Averages") pos(6) rows(1)) ///
 ylabel(, format("%03.1f")) ytitle("SPP Beneficiaries")

* ---- Visualising Multiple Treatment Cut-offs
//Low cut-off
egen cut_low = cut(sisben_score) if sisben_area==3, at(0(2)100)
egen mean_include_low = tag(cut_low)
bysort cut_low: egen bin_low =  mean(beneficiary_spp)

twoway lfitci beneficiary_spp sisben_score if sisben_score < 40.75 & sisben_area==3, sort ///
 || lfitci beneficiary_spp sisben_score if sisben_score >= 40.75   & sisben_area==3, sort ///
 || scatter bin_low cut_low if mean_include_low==1, mc(black) msize(small) saving(low, replace) ///
 legend(off) title("Rural") ytitle("SPP Beneficiary") ylabel(, format("%04.2f")) xline(40.75, lcolor(red))


egen cut_high = cut(sisben_score) if sisben_area==1, at(0(2)100)
egen mean_include_high = tag(cut_high)
bysort cut_high: egen bin_high =  mean(beneficiary_spp)

twoway lfitci beneficiary_spp sisben_score if sisben_score < 57.21 & sisben_area==1, sort ///
 || lfitci beneficiary_spp sisben_score if sisben_score >= 57.21 & sisben_area==1, sort ///
 || scatter bin_high cut_high if mean_include_high==1, mc(black) msize(small) saving(high, replace) ///
 legend(off) title("Metropolitan") ytitle("SPP Beneficiary") ylabel(, format("%04.2f")) xline(57.21, lcolor(red))

graph combine "low" "high"

* ---- Visualising Multiple Treatment Cut-offs
gen round1=floor(running_sisben/2) if sisben_area ==1
gen round3=floor(running_sisben/2) if sisben_area ==3

bys round1 round3 sisben_area: gen n=_n
bysort round1 round3 sisben_area: egen bin_group =  mean(spadies_any)

twoway scatter bin_group sisben_score if n==1&sisben_area ==1, ms(Oh) msize(medlarge) ///
 ||  scatter bin_group sisben_score if n==1&sisben_area ==3, ms(Sh) mcolor(red) msize(medlarge) ///
 || lpoly spadies_any sisben_score if sisben_area ==3&running_sisben<0, bwidth(10) lpattern(dash) lcolor(red) ///
 || lpoly spadies_any sisben_score if sisben_area ==3&running_sisben>=0, bwidth(10) lpattern(dash) lcolor(red) ///
 || lpoly spadies_any sisben_score if sisben_area ==1&running_sisben<0, bwidth(10) lpattern(longdash) lcolor(navy) ///
 || lpoly spadies_any sisben_score if sisben_area ==1&running_sisben>=0, bwidth(10) lpattern(longdash) lcolor(navy) lwidth(thick) ///
 legend(order(1 "High cut-off" 2 "Low cut-off" 3 "Fit (low)" 5 "Fit (high)") pos(6) rows(1)) ///
 xtitle("SISBEN wealth index") ytitle("Studying any tertiary education") ylabel(, format("%03.1f"))

* ---- Extrapolating Treatment Effects Away from the Cut-off
//net install nprobust, from(https://raw.githubusercontent.com/nppackages/nprobust/master/stata) replace
gen c0 = 40.75 in 1
lprobust spadies_any sisben_score if sisben_area==3&sisben_score < 40.75, eval(c0)
local mu_0_l_l = e(Result)[1,5]
local v_0_l_l = e(Result)[1,8]^2

gen c1 = 50 in 1
lprobust spadies_any sisben_score if sisben_area==3&sisben_score >= 40.75, eval(c1)
local mu_1_l_x = e(Result)[1,5]
local v_1_l_x = e(Result)[1,8]^2

generate c2 = 40.75 in 1
replace  c2 = 50    in 2
lprobust spadies_any sisben_score if sisben_area==1&sisben_score < 57.21, eval(c2) covgrid bwselect("mse-dpi")
local mu_0_h_l = e(Result)[1,5]
local mu_0_h_x = e(Result)[2,5]
local v_0_h_l  = e(Result)[1,8]^2
local v_0_h_x  = e(Result)[2,8]^2
local cov      = e(cov_rb)[2,1]

local effect = `mu_1_l_x'-(`mu_0_h_x'+`mu_0_l_l'-`mu_0_h_l')
dis "Effect at 50 is: `effect'"

local variance = `v_0_l_l'+`v_1_l_x'+`v_0_h_l'+`v_0_h_x'-2*`cov'
dis "Variance at 50 is: `variance'"

* ---- Extrapolating Treatment Effects Away from the Cut-off
gen estimate  = .
gen std_error = .
gen runvar    = .

local j=0
foreach num of numlist 41(0.8)57.2 {
    qui lprobust spadies_any sisben_score if sisben_area==3&sisben_score < 40.75, eval(c0)
    local mu_0_l_l = e(Result)[1,5]
    local v_0_l_l = e(Result)[1,8]^2

    qui replace c1 = `num' in 1
    qui lprobust spadies_any sisben_score if sisben_area==3&sisben_score >= 40.75, eval(c1)
    local mu_1_l_x = e(Result)[1,5]
    local v_1_l_x = e(Result)[1,8]^2

    qui replace  c2 = `num' in 2
    qui lprobust spadies_any sisben_score if sisben_area==1&sisben_score < 57.21, eval(c2) covgrid bwselect("mse-dpi")
    local mu_0_h_l = e(Result)[1,5]
    local mu_0_h_x = e(Result)[2,5]
    local v_0_h_l  = e(Result)[1,8]^2
    local v_0_h_x  = e(Result)[2,8]^2
    local cov      = e(cov_rb)[2,1]

    local effect =  `mu_1_l_x'-(`mu_0_h_x'+`mu_0_l_l'-`mu_0_h_l')
    local variance = `v_0_l_l'+`v_1_l_x'+`v_0_h_l'+`v_0_h_x'-2*`cov'
    dis "Effect at `num' is: `effect'"

    local ++j
    qui replace estimate  = `effect'         in `j'
    qui replace std_error = sqrt(`variance') in `j'
    qui replace runvar    = `num'            in `j' 
}
gen LB = estimate+invnormal(0.025)*std_error
gen UB = estimate+invnormal(0.975)*std_error

twoway rarea LB UB runvar, color(gs8%30) ///
  || scatter estimate runvar, ///
legend(order(2 "Point estimate" 1 "95% CI") pos(6) rows(1)) ///
ytitle("Extrapolated ATT") xtitle("Running variable") ///
ylabel(, format("%03.1f")) yline(0, lcolor(black) lpattern(dash))

* ---- Code Call-out 8.3: Marginal Treatment Effects
use "data/Carneiro_et_al_2017.dta", clear
count
local X age age2 r_protest r_cathol r_other elem_f jsec_f edumiss_f elem_m jsec_m edumiss_m rural kmsd prov_*

// calculate number of missings and subset to obs with 0 missings
egen nmiss = rowmiss(`X' learnhr00 dschool kmsmp)
keep if nmiss == 0

sum learnhr00

* ---- Propensity Score Estimation and Common Support
logit dschool kmsmp INT_* `X' 
predict ps_manual

* ---- Propensity Score Estimation and Common Support
// Plot for untreated
twoway histogram ps_manual if dschool==0,             ///
       fraction start(0) bin(30)                      ///
       yscale(range(0 0.10))                          ///
       xtitle("less than upper secondary")            ///
       ytitle("") xlabel(0(.2)1, format("%03.1f"))    ///
       ylabel(0(.02).1, format("%03.1f")) legend(off) ///
       name(panel0, replace) nodraw

// Plot for treated
twoway histogram ps_manual if dschool==1,             ///
       fraction start(0) bin(30)                      ///
       yscale(range(0 0.10))                          ///
       xtitle("less than upper secondary")            ///
       ytitle("") xlabel(0(.2)1, format("%03.1f"))    ///
       ylabel(0(.02).1, format("%03.1f")) legend(off) ///
       name(panel1, replace) nodraw

// combine
graph combine panel0 panel1, col(2) ///
    imargin(zero) graphregion(color(white))

* ---- Propensity Score Estimation and Common Support
reg learnhr00 `X' if dschool==1
matrix delta1_hat = e(b)

reg learnhr00 `X' if dschool==0
matrix delta0_hat = e(b)

matrix delta_diff = delta1_hat - delta0_hat

gen index_X = delta_diff[1,"_cons"]

foreach x of varlist `X' {
    qui replace index_X = index_X + delta_diff[1,"`x'"] * `x'
}

* ---- Propensity Score Estimation and Common Support
xtile xbin = index_X, n(50)

// Create a frame to accumulate results
frame create results
frame results: gen xgrid  = .
frame results: gen pgrid  = .
frame results: gen f_cond = .

forvalues g = 1/50 {
    frame copy default slice_`g'
    frame slice_`g' {
        qui keep if xbin == `g'

        qui summarize index_X
        local xg = r(mean)
        if _N < 50 set obs 50

        qui gen pgrid  = (_n - 1) / 49 in 1/50
        kdensity ps_manual, at(pgrid) generate(fj) nograph
        keep pgrid fj
        keep in 1/50
        qui drop if missing(fj)
        egen rs = total(fj)
        gen  f_cond = fj / rs
        gen  xgrid  = `xg'

        keep xgrid pgrid f_cond
    }
    frame results: frameappend slice_`g'
    frame drop slice_`g'
}

frame change results

* ---- Propensity Score Estimation and Common Support
surface xgrid pgrid f_cond, xtitle("X") ytitle("Propensity score") ztitle("f(P|X)")

* ---- Propensity Score Estimation and Common Support
frame change default

summarize ps_manual if dschool==1, meanonly
local min1 = r(min)
local max1 = r(max)

summarize ps_manual if dschool==0, meanonly
local min0 = r(min)
local max0 = r(max)

local CS_min = max(`min1', `min0')
local CS_max = min(`max1', `max0')

gen CS_dummy = (ps_manual >= `CS_min' & ps_manual <= `CS_max')

tab CS_dummy
keep if CS_dummy == 1

* ---- A Parametric Approach
foreach v of varlist `X' {
    gen PX_`v' = ps_manual * `v'
}

// Estimate outcome model with parametric propensity score
reg learnhr00 `X' PX_* c.ps_manual##c.ps_manual##c.ps_manual##c.ps_manual, vce(robust)

* ---- A Parametric Approach
// Generate marginal treatment effects (dy/dPS)
margins, dydx(ps_manual) at(ps_manual=(0(0.01)1)) saving(mte_grid, replace)

// Examine output of this
preserve
use mte_grid, clear

gen double P   = _at51
gen double mte = _margin
gen double se  = _se_margin

gen double LB = mte + invnormal(0.05)*se
gen double UB = mte + invnormal(0.95)*se

sort P
twoway rarea LB UB P, legend(off) color(gs11%50) ///
|| line  mte P, lwidth(medthick) lcolor(navy)    ///
    xtitle("P(Z,X)") ytitle("MTE") ///
    graphregion(color(white)) plotregion(color(white))
restore

* ---- A Parametric Approach
mtefe learnhr00 `X' ///
    (dschool = kmsmp INT_* `X'), ///
    link(logit) ///
    polynomial(3) ///
    gridpoints(60) ///
    level(90) ///
    second

* ---- Semi-parametric (Local IV) methods
local covs i.r_protest i.r_cathol i.r_other i.elem_f i.jsec_f   ///
           i.edumiss_f i.elem_m i.jsec_m i.edumiss_m i.rural    ///
           i.prov_NSUM i.prov_WSUM i.prov_SSUM i.prov_LAMP      ///
           i.prov_JAKA i.prov_CJAV i.prov_YOGI i.prov_EJAV      ///
           i.prov_BALI i.prov_WNUSA i.prov_SKALI i.prov_SSUL 

//npregress kernel learnhr00 ps_manual `covs'

* ---- Semi-parametric (Local IV) methods
//margins, dydx(ps_manual) at(ps_manual=(0.1(0.1)0.9)) reps(5) asbalanced
//marginsplot

* ---- Semi-parametric (Local IV) methods
mtefe learnhr00 `X' ///
    (dschool = kmsmp INT_* `X'), ///
    link(logit) ///
    semiparametric ///
    kernel(gaussian) ///
    bootreps(50)

* ---- Policy Relevant Treatment Effects
gen _at = round(ps_manual*100)+1
merge m:1 _at using mte_grid

* ---- Policy Relevant Treatment Effects
// Consider movement of low treatment resistence
sum _margin if ps_manual>=0.05 & ps_manual<0.2 & dschool==0

// Consider movement of high treatment resistence
sum _margin if ps_manual>=0.55 & ps_manual<0.7 & dschool==0

* ---- Policy Relevant Treatment Effects
// Re-estimate logit from above
logit dschool kmsmp INT_* `X'

// Predict original linear index
predict xb_orig_idx, xb

// Counterfactual: move everyone 0.1km closer, floor at zero
gen kmsmp_policy = max(kmsmp - 0.1, 0)

// Generate new prediction, swapping out kmsmp contribution only
gen xb_policy_idx = xb_orig_idx - _b[kmsmp]*kmsmp + _b[kmsmp]*kmsmp_policy

// Counterfactual propensity score
gen ps_policy = invlogit(xb_policy_idx)

// Identify individuals shifted by the policy:
// currently untreated whose counterfactual PS exceeds original PS
gen shifted = (dschool==0 & ps_policy > ps_manual)
tab shifted

// PRTE: average MTE over shifted individuals
sum _margin if shifted==1
