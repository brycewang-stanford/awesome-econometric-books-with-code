* Békés and Kézdi, Chapter 14 -- model building for prediction (ch14.do).
* After the authors' ch14-used-cars-log.do, ch14-airbnb-prepare.do and
* ch14-airbnb-prediction.do. The holdout set and the folds use the draws of
* bk_sim.py. The LASSO follows the authors' R code (glmnet), on the design
* matrix and folds the Python script writes; cvlasso is not run.
clear all
set matsize 1000
do bk_setup.do
parity_open ch14

* ---- 14.1 used cars, log prices
do bk_cars.do
global M3 age agesq odometer odometersq LE cond_excellent cond_good dealer
local nplus1=_N+1
set obs `nplus1'
replace age=10 if _n==`nplus1'
replace agesq=age^2 if _n==`nplus1'
replace odometer=12 if _n==`nplus1'
replace odometersq=odometer^2 if _n==`nplus1'
replace LE=1 if _n==`nplus1'
replace XLE=0 if _n==`nplus1'
replace SE=0 if _n==`nplus1'
replace cond_likenew=0 if _n==`nplus1'
replace cond_excellent=1 if _n==`nplus1'
replace cond_good=0 if _n==`nplus1'
replace cylind6=0 if _n==`nplus1'
replace dealer=0 if _n==`nplus1'
regress lnprice $M3
pex ex14_1_log
predict lnpM3 if _n==`nplus1'
generate lnpM3_sig = e(rmse) if _n==`nplus1'
predict lnpM3_spe if _n==`nplus1', stdf
generate lnpM3_80PIlow  = lnpM3 - 1.28*lnpM3_spe
generate lnpM3_80PIhigh = lnpM3 + 1.28*lnpM3_spe
generate pM3_log = exp(lnpM3) * exp(lnpM3_sig^2/2)
generate pM3_log_80PIlow   = exp(lnpM3_80PIlow ) * exp(lnpM3_sig^2/2)
generate pM3_log_80PIhigh  = exp(lnpM3_80PIhigh) * exp(lnpM3_sig^2/2)
regress price $M3
pex ex14_1_level
predict pM3_level if _n==`nplus1'
predict pM3_level_spe if _n==`nplus1', stdf
generate pM3_level_80PIlow  = pM3_level - 1.28*pM3_level_spe
generate pM3_level_80PIhigh = pM3_level + 1.28*pM3_level_spe
local i = `nplus1'
pnum ex14_1_pred lnp lnpM3[`i'] lnp_sig lnpM3_sig[`i'] lnp_spe lnpM3_spe[`i'] lnp_80lo lnpM3_80PIlow[`i'] lnp_80hi lnpM3_80PIhigh[`i'] p_log pM3_log[`i'] p_log_80lo pM3_log_80PIlow[`i'] p_log_80hi pM3_log_80PIhigh[`i'] p_level pM3_level[`i'] p_level_spe pM3_level_spe[`i'] p_level_80lo pM3_level_80PIlow[`i'] p_level_80hi pM3_level_80PIhigh[`i']

* ---- 14.2 Airbnb, Hackney: data preparation (ch14-airbnb-prepare.do)
import delimited "$bk/airbnb_london_cleaned.csv", bindquote(strict) clear
keep if neighbourhood_cleansed=="Hackney"
* "NA" strings: the authors' commented-out destring step
destring price bathrooms beds review_scores_rating reviews_per_month host_response_rate cleaning_fee ///
    number_of_reviews guests_included extra_people minimum_nights accommodates, replace force
rename cleaning_fee usd_cleaning_fee
rename host_response_rate p_host_response_rate
generate n_accommodates = accommodates
generate n_bathrooms = bathrooms
generate n_review_scores_rating = review_scores_rating
generate n_number_of_reviews = number_of_reviews
generate n_guests_included = guests_included
generate n_reviews_per_month = reviews_per_month
rename (extra_people minimum_nights beds) n_=
generate n_days_since= date(calendar_last_scraped,"YMD")-date(first_review,"YMD")
replace property_type="House" if property_type=="Townhouse"
keep if inlist(property_type, "Apartment", "House" )
encode property_type, gen( f_property_type)
encode room_type , gen(f_room_type)
replace cancellation_policy="strict" if cancellation_policy=="super_strict_30" | cancellation_policy=="super_strict_60"
encode cancellation_policy , gen(f_cancellation_policy)
replace bed_type="Couch" if bed_type=="Futon" | bed_type=="Pull-out Sofa" | bed_type=="Airbed"
encode bed_type, gen( f_bed_type)
encode neighbourhood_cleansed, gen (f_neighbourhood_cleansed)
rename (hourcheckin - wirelessinternet) d_=
keep id price d_* n_* f_* p_* usd_* neighbourhood_cleansed cancellation_policy room_type property_type
global HASMISSING bathrooms beds review_scores_rating reviews_per_month
replace n_days_since = 0 if n_days_since==.
foreach x in $HASMISSING {
    generate d_missing_`x' = n_`x'==.
    summarize n_`x'
    replace n_`x' = r(mean) if n_`x'==.
}
pstat ex14_2_price_all price, stats(N mean sd min max p50 p99)
generate lnprice=log(price)
drop if price==.
keep if price<1000
drop if n_accommodates>7 | n_accommodates==.
pstat ex14_2_by_acc price, stats(N mean min max) by(n_accommodates)
generate n_accommodates2= n_accommodates^2
regress lnprice n_accommodates n_accommodates2
pex ex14_2_acc_quad
generate ln_accommodates=ln(n_accommodates)
regress lnprice ln_accommodates
pex ex14_2_acc_log
regress lnprice n_accommodates
pex ex14_2_acc_lin
pstat ex14_2_by_beds price, stats(N mean min max) by(n_beds)
generate     f_bathroom=1
replace f_bathroom=0 if n_bathrooms<1
replace f_bathroom=2 if n_bathrooms>=2
pstat ex14_2_by_bath price, stats(N p50 mean) by(f_bathroom)
generate ln_number_of_reviews=ln( n_number_of_reviews+1)
generate f_number_of_reviews=1
replace f_number_of_reviews=0 if n_number_of_reviews==0
replace f_number_of_reviews=2 if n_number_of_reviews>50
pstat ex14_2_by_reviews price, stats(N p50 mean) by(f_number_of_reviews)
regress lnprice i.f_number_of_reviews
pex ex14_2_reviews_cat
regress lnprice ln_number_of_reviews
pex ex14_2_reviews_log
generate ln_days_since= log(n_days_since)
generate ln_days_since2 = ln_days_since^2
regress lnprice ln_days_since*
pex ex14_2_days
generate ln_days_since3 = ln_days_since^3
generate n_days_since2=n_days_since^2
generate n_days_since3=n_days_since^3
generate ln_review_scores_rating =log(n_review_scores_rating )
regress lnprice n_review_scores_rating
pex ex14_2_rating
regress lnprice ln_review_scores_rating
pex ex14_2_rating_log
regress lnprice n_minimum_nights
pex ex14_2_minnights
generate f_minimum_nights=1
replace f_minimum_nights=2 if n_minimum_nights==2 |n_minimum_nights==3
replace f_minimum_nights=3 if n_minimum_nights>2
regress lnprice i.f_minimum_nights
pex ex14_2_minnights_cat
foreach v in property_type room_type cancellation_policy bed_type {
    pstat ex14_2_by_`v' price, stats(N mean) by(f_`v')
}

* ---- the models (ch14-airbnb-prediction.do)
local M1 n_accommodates
local M2 `M1' n_beds n_days_since i.f_property_type i.f_room_type i.f_bed_type
local M3 `M2' i.f_bathroom i.f_cancellation_policy n_review_scores_rating d_missing_review_scores_rating i.f_number_of_reviews
local M4 `M3' n_accommodates2 n_days_since2 n_days_since3
local M5 `M4' i.f_room_type##i.f_property_type i.f_number_of_reviews##i.f_property_type
local M6 `M5' d_airconditioning##i.f_property_type d_petsallowed##i.f_property_type
local AMEN hourcheckin doorman freeparkingonpremises internet paidparkingoffpremises shampoo wheelchairaccessible doormanentry freeparkingonstreet iron smartlock wirelessinternet breakfast dryer gym keypad petsliveonthisproperty smokedetector buzzerwirelessintercom elevatorinbuilding hairdryer kitchen pool smokingallowed cabletv essentials hangers laptopfriendlyworkspace privateentrance suitableforevents carbonmonoxidedetector familykidfriendly heating lockonbedroomdoor privatelivingroom tv cats fireextinguisher hottub lockbox safetycard washer dogs firstaidkit indoorfireplace otherpets selfcheckin washerdryer
local M7 `M6'
local M8 `M6'
foreach a of local AMEN {
    local M7 `M7' d_`a'
}
foreach a of local AMEN {
    local M8 `M8' i.f_property_type##i.d_`a'
}
foreach a of local AMEN {
    local M8 `M8' i.f_bed_type##i.d_`a'
}

* holdout set: the draws of bk_sim.py in place of uniform()
preserve
import delimited using "$bk/sim/ch14_airbnb.csv", clear asdouble
tempfile u
save `u'
restore
merge 1:1 id using `u', keep(master match) nogen
generate temprand = u_holdout
centile temprand, centile(20)
local c20 = r(c_1)
generate holdout = temprand<r(c_1)
generate workset = temprand>=r(c_1)
quietly count if holdout==1
local nh = r(N)
quietly count if workset==1
pnum ex14_2_split c20 `c20' n_holdout `nh' n_workset r(N)

preserve
keep if workset==1
forvalues i=1/8 {
    quietly reg price `M`i''
    local r2 = e(r2)
    local rmse = e(rmse)
    quietly estat ic
    matrix out=r(S)
    pnum ex14_2_fit r2_M`i' `r2' rmse_M`i' `rmse' bic_M`i' out[1,6]
}
restore

* five-fold cross-validation on the work set
preserve
keep if workset==1
replace temprand = u_fold
generate testfold = 0
sort temprand
forvalues i=1/5 {
    replace testfold = `i' if testfold==0 & _n<= (`i'/5)*_N
}
forvalues i=1/8 {
    local msetest_M`i'=0
    local msetrain_M`i'=0
    quietly forvalues j=1/5 {
        regress price `M`i'' if testfold!=`j'
        predict phat
        generate e2 = (price-phat)^2
        summarize e2 if testfold==`j'
        local msetest_M`i' = `msetest_M`i'' + r(mean)
        summarize e2 if testfold!=`j'
        local msetrain_M`i' = `msetrain_M`i'' + r(mean)
        drop e2 phat
    }
    pnum ex14_2_cv train_M`i' sqrt(`msetrain_M`i''/5) test_M`i' sqrt(`msetest_M`i''/5)
}
restore

* LASSO on M8 (the R code: glmnet, lambda = 0.05, ..., 1, five-fold CV): the
* design matrix and the folds come from the Python script; lasso at each
* lambda on each training fold, the MSE pooled over the test folds
preserve
import delimited using "$bk/sim/ch14_lasso_design.csv", clear asdouble
unab X : x*
local L
forvalues k = 20(-1)1 {
    local L `L' `=`k'/20'
}
matrix MSE = J(20, 2, 0)
local N = _N
forvalues j = 1/5 {
    quietly lasso linear price `X' if testfold!=`j', selection(none) lambda(`L') tolerance(1e-12)
    forvalues k = 1/20 {
        quietly lassoselect id = `k'
        matrix MSE[`k', 1] = e(lambda_sel)
        quietly predict double ph, penalized
        quietly generate double e2 = (price-ph)^2 if testfold==`j'
        quietly summarize e2
        matrix MSE[`k', 2] = MSE[`k', 2] + r(sum)/`N'
        drop ph e2
    }
}
local args
local best = 1
forvalues k = 1/20 {
    local args `args' mse_l`=round(100*MSE[`k',1])' MSE[`k',2]
    if MSE[`k', 2] < MSE[`best', 2] local best = `k'
}
pnum ex14_2_lasso_cv `args'
local lmin = MSE[`best', 1]
quietly lasso linear price `X', selection(none) lambda(`lmin') tolerance(1e-12)
quietly lassoselect id = 1
pnum ex14_2_lasso lambda_min `lmin' nzero e(k_nonzero_sel) cv_rmse sqrt(MSE[`best',2])
restore

* M7 on the work set, evaluated on the holdout set
quietly reg price `M7' if workset==1
predict phat if holdout==1
predict spe if holdout==1, stdf
generate pi80lo = phat - 1.28*spe
generate pi80hi = phat + 1.28*spe
generate e2 = (price-phat)^2 if holdout==1
quietly summarize e2
local rmse = sqrt(r(mean))
quietly summarize phat if holdout==1
pnum ex14_2_holdout N_phat r(N) mean_phat r(mean) sd_phat r(sd) min_phat r(min) max_phat r(max) rmse `rmse'
pstat ex14_2_holdout_phat phat if holdout==1, stats(mean) by(n_accommodates)
pstat ex14_2_holdout_lo pi80lo if holdout==1, stats(mean) by(n_accommodates)
pstat ex14_2_holdout_hi pi80hi if holdout==1, stats(mean) by(n_accommodates)

parity_close
