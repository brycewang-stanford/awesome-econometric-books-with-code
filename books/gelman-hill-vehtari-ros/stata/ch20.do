* Regression and Other Stories, Chapter 20 -- Stata reference run.
do ros_setup.do
parity_open ch20
rosuse electric
keep if !missing(supp)
forvalues k = 1/4 {
    logit supp pre_test if grade == `k'
    pex sec20_`k'_grade`k'_choice
    regress post_test supp pre_test if grade == `k'
    pex sec20_`k'_grade`k'_supp
}
parity_close
