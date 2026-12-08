* Regression and Other Stories, Chapter 19 -- Stata reference run.
do ros_setup.do
parity_open ch19
rosuse electric
forvalues k = 1/4 {
    regress post_test treatment if grade == `k'
    pex sec19_`k'_grade`k'_simple
    regress post_test treatment pre_test if grade == `k'
    pex sec19_`k'_grade`k'_pretest
}
regress post_test treatment pre_test c.treatment#c.pre_test if grade == 4
pex sec19_5_grade4_inter
parity_close
