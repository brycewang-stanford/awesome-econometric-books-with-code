* Heiss and Brunner, Using R for Introductory Econometrics, Chapter 9 --
* Stata reference run (ch09.do). Run ch09_specification.py first: it saves
* the simulation draws that this file reads.
clear all
do hr_setup.do
parity_open ch09

use "$hd/hprice1.dta", clear
regress price lotsize sqrft bdrms
pex ex9_2
predict double yhat, xb
generate double fitted_sq = yhat^2
generate double fitted_cub = yhat^3
regress price lotsize sqrft bdrms fitted_sq fitted_cub
pex ex9_2_reset_reg
test fitted_sq fitted_cub
psc ex9_2_f_manual r(F)
psc ex9_2_p_manual r(p)
psc ex9_2_f_auto r(F)
psc ex9_2_p_auto r(p)
generate double ln_lotsize = log(lotsize)
generate double ln_sqrft = log(sqrft)
regress price lotsize sqrft bdrms ln_lotsize ln_sqrft
pex sec9_1_nonnested
test ln_lotsize ln_sqrft
psc sec9_1_anova1 r(F)
test lotsize sqrft
psc sec9_1_anova2 r(F)

use "$hd/lawsch85.dta", clear
count if missing(LSAT)
local miss = r(N)
egen nmiss = rowmiss(_all)
count if nmiss == 0
local complete = r(N)
quietly summarize LSAT
local m = r(mean)
generate double ln_salary = log(salary)
regress ln_salary LSAT cost age
pex sec9_4_missings_reg
pnum sec9_4_missings miss_LSAT `miss' complete_cases `complete' LSAT_mean `m' nobs e(N)

use "$hd/rdchem.dta", clear
regress rdintens sales profmarg
pex sec9_5_outliers_reg
predict double rs, rstudent
quietly summarize rs
pnum sec9_5_outliers studres_max r(max) studres_min r(min)
generate double sales1000 = sales/1000
regress rdintens sales1000 profmarg
pex sec9_6_ols
qreg rdintens sales1000 profmarg
pex sec9_6_lad

parity_close
