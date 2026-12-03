* Békés and Kézdi, Chapter 11 -- modeling probabilities (ch11.do).
* After the authors' ch11-smoking-health-risk.do and ch11-australia-rainfall-predict.do.
clear all
do bk_setup.do
parity_open ch11

* ---- 11.1 smoking and health: data preparation
import delimited "$bk/share-health.csv", clear asdouble
generate healthy = sphus==1 | sphus==2 if sphus>0 & sphus<=5
drop if healthy==.
generate baseline = wave==4
generate endline  = wave==6
generate temp = healthy==1 if endline==1
egen stayshealthy = max(temp), by(mergeid)
drop temp
keep if stayshealthy==1 | stayshealthy==0
keep if baseline==1
keep if age>=50 & age<=60
keep if healthy==1
recode smoking 5=0
keep if smoking==1 | smoking==0
recode ever_smoked 5=0
keep if ever_smoked ==1 | ever_smoked ==0
rename eduyears_mod eduyears
generate exerc = br015==1 if br015>0
replace bmi=. if bmi<0
rename income_pct_w4 income10
generate married = mar_stat==1 | mar_stat==2
replace eduyears=. if eduyears<0
foreach v in stayshealthy smoking ever_smoked female age income10 eduyears bmi exerc {
    quietly summarize `v'
    pnum ex11_1_summ_all N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}
drop if bmi==.
drop if eduyears==.
drop if exerc==.
foreach v in stayshealthy smoking ever_smoked female age income10 eduyears bmi exerc {
    quietly summarize `v'
    pnum ex11_1_summ N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}
ptab ex11_1_country country
save "`c(tmpdir)'/bk_ch11_share.dta", replace

* ---- LPM
regress stayshealthy smoking, robust
pex ex11_1_lpm1
regress stayshealthy smoking ever_smoked, robust
pex ex11_1_lpm2
mkspline eduy_08 8 eduy_818 18 eduy_18p = eduyears
mkspline bmi_1635 35 bmi_3545 = bmi
local X smoking ever_smoked female age eduy_08 eduy_818 eduy_18p income10 bmi_1635 bmi_3545 exerc
regress stayshealthy `X' i.country, robust
pex ex11_1_lpm
predict p_lpm
pstat ex11_1_p_lpm p_lpm, stats(N mean sd min max p1 p5 p25 p50 p75 p95 p99)
xtile q100_lpm = p_lpm, nquantiles(100)
foreach q in 100 1 {
    local nm = cond(`q'==100, "top", "bottom")
    foreach v in smoking ever_smoked female age eduyears income10 bmi exerc {
        quietly summarize `v' if q100_lpm==`q'
        pnum ex11_1_`nm' N_`v' r(N) mean_`v' r(mean)
    }
}

* ---- logit and probit, average marginal effects
logit stayshealthy `X' i.country
pex ex11_1_logit
local pr2_logit = e(r2_p)
predict p_logit
pstat ex11_1_p_logit p_logit, stats(N mean sd min max p1 p50 p99)
margins, dydx(`X') post
pex ex11_1_logit_me
probit stayshealthy `X' i.country
pex ex11_1_probit
local pr2_probit = e(r2_p)
predict p_probit
pstat ex11_1_p_probit p_probit, stats(N mean sd min max p1 p50 p99)
margins, dydx(`X') post
pex ex11_1_probit_me

* ---- predicted probabilities by outcome
regress stayshealthy smoking
predict p_lpmbase
foreach y in 0 1 {
    foreach p in p_lpmbase p_lpm p_logit p_probit {
        quietly summarize `p' if stayshealthy==`y', detail
        pnum ex11_1_pred_mean `y'_`p' r(mean)
    }
}
foreach y in 0 1 {
    foreach p in p_lpmbase p_lpm p_logit p_probit {
        quietly summarize `p' if stayshealthy==`y', detail
        pnum ex11_1_pred_median `y'_`p' r(p50)
    }
}

* ---- calibration
egen p_lpm_bins = cut(p_lpm), at(0 0.2(0.05)0.85 1.05)
egen p_logit_bins = cut(p_logit), at(0 0.2(0.05)0.85 1.05)
pstat ex11_1_calib_lpm p_lpm, stats(min max mean N) by(p_lpm_bins)
pstat ex11_1_calib_lpm_y stayshealthy, stats(mean) by(p_lpm_bins)
pstat ex11_1_calib_logit p_logit, stats(min max mean N) by(p_logit_bins)
pstat ex11_1_calib_logit_y stayshealthy, stats(mean) by(p_logit_bins)

* ---- goodness of fit
quietly regress stayshealthy `X' i.country
local R2_lpm = e(r2)
quietly summarize stayshealthy
local var_y = r(sd)^2
foreach m in lpm logit probit {
    generate sqd_`m' = (stayshealthy - p_`m')^2
    generate logl_`m' = stayshealthy*ln(p_`m') + (1-stayshealthy)*ln(1-p_`m')
}
quietly summarize sqd_lpm
local b_lpm = r(mean)
quietly summarize logl_lpm
local l_lpm = r(mean)
quietly summarize sqd_logit
local b_logit = r(mean)
quietly summarize logl_logit
local l_logit = r(mean)
quietly summarize sqd_probit
local b_probit = r(mean)
quietly summarize logl_probit
local l_probit = r(mean)
pnum ex11_1_fit R2_lpm `R2_lpm' brier_lpm `b_lpm' logl_lpm `l_lpm' brier_logit `b_logit' r2_logit 1-`b_logit'/`var_y' logl_logit `l_logit' brier_probit `b_probit' r2_probit 1-`b_probit'/`var_y' logl_probit `l_probit' pseudoR2_logit `pr2_logit' pseudoR2_probit `pr2_probit'

* ---- the same with education knots at 8 and 16
use "`c(tmpdir)'/bk_ch11_share.dta", clear
mkspline eduy_08 8 eduy_818 16 eduy_18p = eduyears
mkspline bmi_1635 35 bmi_3545 = bmi
logit stayshealthy `X' i.country
pex ex11_1_logit16
probit stayshealthy `X' i.country
pex ex11_1_probit16
erase "`c(tmpdir)'/bk_ch11_share.dta"

* ---- 11.2 Australian rainfall forecasts
import delimited "$bk/rainfall_australia.csv", clear asdouble
keep if station_name=="DARWIN AIRPORT"
ptab ex11_2_horizons bd_fc_before_start
keep if bd_fc_before_start == 39
foreach v in prob daily_sum {
    quietly summarize `v'
    pnum ex11_2_summ N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}
generate rain_prob_fc = prob/100
generate rain = daily_sum
egen bin = cut(rain_prob_fc), at(0(0.1)1)
replace bin = bin + 0.05
replace bin = 0 if rain_prob_fc==0
pstat ex11_2_bins rain_prob_fc, stats(min max N) by(bin)
pstat ex11_2_calib rain, stats(mean) by(bin)
pstat ex11_2_calib_fc rain_prob_fc, stats(mean) by(bin)

parity_close
