* Cunningham, Causal Inference: The Mixtape (2021), Chapter 9 -- Stata reference run.
* The book's code (castle_1.do, castle_2.do, castle_4.do, castle_5.do, abortion_dd.do,
* abortion_ddd.do, abortion_dd2.do, abortion_ddd2.do) plus the export lines. These regressions carry dozens of
* fixed-effect and trend dummies, some dropped for collinearity, so the
* coefficients the book reports (post, the leads and lags, the repeal-by-year
* interactions) are exported one by one with psc.
* Packages: bacondecomp (ssc install bacondecomp). The book's ddtiming
* (net install ddtiming, from(https://tgoldring.com/code/)) gives the same
* decomposition.
version 18
clear
set more off
adopath + "../../../tools/stata"
if "$mixtape" == "" global mixtape "https://github.com/scunning1975/mixtape/raw/master"
capture which bacondecomp
if _rc ssc install bacondecomp, replace
parity_open ch09

* 9.1 Castle doctrine and homicides, DD (castle_1.do)
use "$mixtape/castle.dta", clear
global demo blackm_15_24 whitem_15_24 blackm_25_44 whitem_25_44
global lintrend trend_1-trend_51
global region r20001-r20104
global spending l_exp_subsidy l_exp_pubwelfare
global xvar l_police unemployrt poverty l_income l_prisoner l_lagprisoner $demo $spending
xi: xtreg l_homicide i.year $region $xvar $lintrend post [aweight=popwt], fe vce(cluster sid)
psc ex9_1_post _b[post]
psc ex9_1_post_se _se[post]
psc ex9_1_n e(N)

* 9.2 Event study, lag0 omitted (castle_2.do)
xi: xtreg l_homicide i.year $region lead9 lead8 lead7 lead6 lead5 lead4 lead3 lead2 lead1 lag1-lag5 [aweight=popwt], fe vce(cluster sid)
foreach v in lead9 lead8 lead7 lead6 lead5 lead4 lead3 lead2 lead1 lag1 lag2 lag3 lag4 lag5 {
    psc ex9_2_`v' _b[`v']
    psc ex9_2_`v'_se _se[`v']
}

* 9.3 Goodman-Bacon decomposition (castle_5.do)
areg l_homicide post i.year, a(sid) robust
psc ex9_3_twfe _b[post]
psc ex9_3_twfe_se _se[post]
xtset sid year
bacondecomp l_homicide post, ddetail
psc ex9_3_bacon _b[post]
* e(sumdd) lists every 2x2 comparison (Early_v_Late, Late_v_Early, ...,
* Never_v_timing); aggregate the timing comparisons as the decomposition table does.
matrix S = e(sumdd)
local rn : rownames S
local i = 0
local wt = 0
local wb = 0
foreach r of local rn {
    local ++i
    if substr("`r'", 1, 5) == "Never" {
        psc ex9_3_never_beta S[`i', 1]
        psc ex9_3_never_weight S[`i', 2]
    }
    else {
        local wt = `wt' + S[`i', 2]
        local wb = `wb' + S[`i', 1]*S[`i', 2]
    }
}
psc ex9_3_timing_weight `wt'
psc ex9_3_timing_beta `wb'/`wt'

* 9.4 Abortion legalization and gonorrhea, DD for black women 15-19 (abortion_dd.do)
use "$mixtape/abortion.dta", clear
xi: reg lnr i.repeal*i.year i.fip acc ir pi alcohol crack poverty income ur if bf15==1 [aweight=totpop], cluster(fip)
forvalues y = 1986/2000 {
    * omitted (collinear) terms have _se = 0 and are not exported
    capture local se = _se[_IrepXyea_1_`y']
    if _rc == 0 & `se' > 0 {
        psc ex9_4_dd_`y' _b[_IrepXyea_1_`y']
        psc ex9_4_dd_`y'_se _se[_IrepXyea_1_`y']
    }
}
psc ex9_4_n e(N)

* 9.5 DDD: 15-19 vs 25-29 year-olds (abortion_ddd.do)
use "$mixtape/abortion.dta", clear
gen yr = (repeal) & (younger == 1)
gen wm = (wht == 1) & (male == 1)
gen wf = (wht == 1) & (male == 0)
gen bm = (wht == 0) & (male == 1)
gen bf = (wht == 0) & (male == 0)
char year[omit] 1985
char repeal[omit] 0
char younger[omit] 0
char fip[omit] 1
char fa[omit] 0
char yr[omit] 0
xi: reg lnr i.repeal*i.year i.younger*i.repeal i.younger*i.year i.yr*i.year i.fip*t acc pi ir alcohol crack poverty income ur if bf==1 & (age==15 | age==25) [aweight=totpop], cluster(fip)
forvalues y = 1986/2000 {
    * omitted (collinear) terms have _se = 0 and are not exported
    capture local se = _se[_IyrXyea_1_`y']
    if _rc == 0 & `se' > 0 {
        psc ex9_5_ddd_`y' _b[_IyrXyea_1_`y']
        psc ex9_5_ddd_`y'_se _se[_IyrXyea_1_`y']
    }
}
psc ex9_5_n e(N)

* 9.6 DD for black women 20-24 (abortion_dd2.do)
use "$mixtape/abortion.dta", clear
char year[omit] 1985
xi: reg lnr i.repeal*i.year i.fip acc ir pi alcohol crack poverty income ur if (race==2 & sex==2 & age==20) [aweight=totpop], cluster(fip)
forvalues y = 1986/2000 {
    capture local se = _se[_IrepXyea_1_`y']
    if _rc == 0 & `se' > 0 {
        psc ex9_6_dd_`y' _b[_IrepXyea_1_`y']
        psc ex9_6_dd_`y'_se _se[_IrepXyea_1_`y']
    }
}
psc ex9_6_n e(N)

* 9.6 DDD: 20-24 vs 25-29 year-olds (abortion_ddd2.do)
use "$mixtape/abortion.dta", clear
gen younger2 = 0
replace younger2 = 1 if age == 20
gen yr2 = (repeal==1) & (younger2==1)
gen wm = (wht==1) & (male==1)
gen wf = (wht==1) & (male==0)
gen bm = (wht==0) & (male==1)
gen bf = (wht==0) & (male==0)
char year[omit] 1985
char repeal[omit] 0
char younger2[omit] 0
char fip[omit] 1
char fa[omit] 0
char yr2[omit] 0
xi: reg lnr i.repeal*i.year i.younger2*i.repeal i.younger2*i.year i.yr2*i.year i.fip*t acc pi ir alcohol crack poverty income ur if bf==1 & (age==20 | age==25) [aweight=totpop], cluster(fip)
forvalues y = 1986/2000 {
    capture local se = _se[_Iyr2Xyea_1_`y']
    if _rc == 0 & `se' > 0 {
        psc ex9_7_ddd_`y' _b[_Iyr2Xyea_1_`y']
        psc ex9_7_ddd_`y'_se _se[_Iyr2Xyea_1_`y']
    }
}
psc ex9_7_n e(N)

* 9.7 Baker's simulation (baker.do) uses Stata's random numbers; the Python
* notebook redraws the same process with NumPy, so there is nothing to compare.

parity_close
