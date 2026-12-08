* Targeted Learning in R (tlverse handbook), Chapter 6: Super Learning (sl3).
do tl_setup.do
parity_open ch06

* 6.1 the task's imputation, from the raw data
import delimited using "$tl/washb.csv", clear asdouble varnames(1) bindquote(strict)
foreach v in momage momheight {
    quietly summarize `v', detail
    local med_`v' = r(p50)
    quietly count if missing(`v')
    local nm_`v' = r(N)
    quietly replace `v' = `med_`v'' if missing(`v')
    quietly summarize `v'
    local mean_`v' = r(mean)
}
pnum ex6_1 momage_median `med_momage' momheight_median `med_momheight' momage_nmiss `nm_momage' momheight_nmiss `nm_momheight' momage_mean_imp `mean_momage' momheight_mean_imp `mean_momheight'

* 6.2 the GLM learner, 6.3 its 10-fold CV risk (folds from Python)
import delimited using "$tl/sl3_task.csv", clear asdouble varnames(1) case(preserve)
file open fn using "$tl/sl3_names.txt", read
file read fn names
file close fn
regress whz `names'
pex ex6_2
gen double sq = .
forvalues k = 1/10 {
    quietly regress whz `names' if fold != `k'
    quietly predict double p if fold == `k', xb
    quietly replace sq = (p - whz)^2 if fold == `k'
    drop p
}
quietly summarize sq
pnum ex6_3 cv_risk r(mean) cv_se r(sd)/sqrt(r(N))

* 6.4 the exercise: chspred
import delimited using "$tl/chspred.csv", clear asdouble varnames(1)
logit mi waist alcoh hdl beta smoke ace ldl bmi aspirin gend age estrgn glu ins cysgfr dm fetuina whr hsed race logcystat logtrig logcrp logcre health logkcal sysbp
pex ex6_4
logit mi smoke beta
pex ex6_4_curated
parity_close
