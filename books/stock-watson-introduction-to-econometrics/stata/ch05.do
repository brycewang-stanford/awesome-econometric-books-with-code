* Stock and Watson 4e, Chapter 5 -- equations 5.8 and 5.18 and the economic
* value of education box (SW_4E_ch5.do, ch5_4e_economic_value_box.do).
clear all
do sw_setup.do
parity_open ch05

use "$sw/caschool.dta", clear
regress testscr str, r
pex sec5_1_ols
regress testscr str
pex sec5_1_homoskedastic
gen d = (str < 20)
regress testscr d, r
pex sec5_2_dummy

use "$sw/ch5_cps_box.dta", clear
psum sec5_3_summ ahe yrseduc
regress ahe yrseduc, robust
pex sec5_3_ols
pnum sec5_3_fit r2 e(r2) ser e(rmse)
predict u5, residual
foreach e in 10 12 16 {
    summarize u5 if yrseduc == `e'
    pnum sec5_3_resid`e' mean r(mean) sd r(sd) N r(N)
}

parity_close
