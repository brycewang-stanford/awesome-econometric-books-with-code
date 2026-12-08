* Guo and Fraser, Propensity Score Analysis, Chapter 10 (Section 10.6).
* gpscore / doseresponse (st0150) are not run: StatsPAI has no counterpart.
clear all
do gf_setup.do
parity_open ch10

use "$psa/ch10/chpt10", clear
gen kadc_ds=0
replace kadc_ds=1 if k_adc >0 & k_adc < 34
replace kadc_ds=2 if k_adc >= 34
mlogit kadc_ds pcg_adc age97 mratio96 pcged97 black, baseoutcome(2)
pall sec10_6_1_mlogit
predict double prob0 prob1 prob2
gen double dose_w=1/prob0 if kadc_ds==0
replace dose_w=1/prob1 if kadc_ds==1
replace dose_w=1/prob2 if kadc_ds==2
foreach v in prob0 prob1 prob2 {
    quietly summarize `v'
    pnum sec10_6_1_w `v' r(mean)
}
quietly summarize dose_w
pnum sec10_6_1_w w_mean r(mean) w_sd r(sd) w_min r(min) w_max r(max)
gen kadc_ds0 = kadc_ds==0
gen kadc_ds1 = kadc_ds==1
regress lwss97 male black age97 pcged97 mratio96 pcg_adc kadc_ds0 kadc_ds1, vce(cluster pcg_id)
pex sec10_6_1_ols
regress lwss97 male black age97 pcged97 mratio96 pcg_adc kadc_ds0 kadc_ds1 [pweight=dose_w], vce(cluster pcg_id)
pex sec10_6_1_ols_w

drop if k_adc==0
gen g1 = k_adc<=25
gen g2 = k_adc>25 & k_adc<=60
gen g3 = k_adc >60
foreach v in pcg_adc age97 male black mratio96 pcged97 {
    foreach g in g1 g2 g3 {
        pttest sec10_6_2_ttest `v' `g' _`v'_`g'
    }
}
parity_close
